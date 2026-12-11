/*
 * Copyright (C) 2016 by Glenn Hickey (hickey@soe.ucsc.edu)
 *
 * Released under the MIT license, see LICENSE.txt
 */

// Merge chromosome HAL files into one big one.  Only star trees with same root name supported (ie what comes out of cactus-align-batch). 

//#define debug

#include <cstdlib>
#include <cstring>
#include <iostream>
#include <cassert>
#include <fstream>
#include <deque>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <atomic>
#include <exception>
#include <functional>
#include <limits>
#include <condition_variable>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

#include <H5Cpp.h>
#include <hdf5.h>
#include <lz4.h>
#include <lz4hc.h>
#include <zlib.h>
#include <zstd.h>

#include "hal.h"

using namespace std;
using namespace hal;

static void initParser(CLParser* optionsParser) {
    optionsParser->addArgument("inFiles", "comma-separated (only way in HAL parser!) list of input HAL files to merge");
    optionsParser->addArgument("outFile", "output HAL file");
    optionsParser->addOptionFlag("progress",
                                 "show progress",
                                 false);
    optionsParser->addOption("threads", "threads to compress and decompress with (hdf5 HALs only)", 1);
    optionsParser->addOption("ignoreGenomes",
                             "comma-separated (no spaces) list of the root's children to leave out of the merge",
                             "\"\"");
    optionsParser->setDescription("Merge chromosome HALs into combined file.  Ancestral sequences are renamed as needed to avoid conflicts"
        ". Star trees only");
}

// we expect to see the same ancestor sequence names in multiple input files. we uniqify them by adding
// _i to them where i is the file's position in the input.
static string anc_seq_name(const string& seq_name, size_t idx) {
    return seq_name + "_" + to_string(idx);
}

// where an input's child goes in the merged root, if it's left out
static const size_t NO_CHILD = numeric_limits<size_t>::max();

// get the dimensions from all genomes in all input files
static pair<string, unordered_map<string, vector<Sequence::Info>>> get_hal_dimensions(CLParser* optionsParser,
                                                                                      const vector<string>& hal_paths,
                                                                                      const unordered_set<string>& ignore) {
    // genome -> dimensions (covering all input)
    unordered_map<string, vector<Sequence::Info>> dimensions;
    // to check uniqueness
    unordered_set<string> sequence_names;

    string root_name;
    for (size_t i = 0; i < hal_paths.size(); ++i) {
        const string& hal_path = hal_paths[i];
        
        // open the hal file
        AlignmentConstPtr alignment(openHalAlignment(hal_path, optionsParser, READ_ACCESS));
    
        // for every genome
        vector<string> genome_names = alignment->getChildNames(alignment->getRootName());
        genome_names.push_back(alignment->getRootName());
        if (root_name.empty()) {
            root_name = alignment->getRootName();
        } else if (alignment->getRootName() != root_name) {
            throw hal_exception("Root mismatch: " + root_name + " vs " + alignment->getRootName());        
        }
        for (const string& genome_name : genome_names) {
            const Genome* genome = alignment->openGenome(genome_name);
            // only the root and its children get copied, so anything below them would be silently dropped
            if (genome->getParent() && genome->getNumChildren() > 0) {
                throw hal_exception("Only star trees (the root's children are all leaves) can be merged, but " +
                                    genome_name + " in " + hal_path + " has children");
            }
            if (ignore.count(genome_name)) {
                if (!genome->getParent()) {
                    throw hal_exception("The root, " + genome_name + ", can't be left out");
                }
                alignment->closeGenome(genome);
                continue;
            }
            vector<Sequence::Info>& genome_dimensions = dimensions[genome_name];
            // for every sequence
            for (SequenceIteratorPtr seqIt = genome->getSequenceIterator(); not seqIt->atEnd(); seqIt->toNext()) {
                const Sequence *sequence = seqIt->getSequence();
                // add a little suffix to make ancestral sequences unique
                string seq_name = genome->getParent() ? sequence->getName() : anc_seq_name(sequence->getName(), i);
                genome_dimensions.emplace_back(seq_name,
                                               sequence->getSequenceLength(),
                                               sequence->getNumTopSegments(),
                                               sequence->getNumBottomSegments());
                string full_name = genome_name + "." + seq_name;
                if (sequence_names.count(full_name)) {
                    throw hal_exception("Duplicate sequence name found: " + full_name);
                } else {
                    sequence_names.insert(full_name);
                }
            }
            alignment->closeGenome(genome);        
        }
    }
    return make_pair(root_name, dimensions);
}

// append each input hal to the out_alignment, one after another.  all arrays are copied over,
// but need to be adjsuted to reflect their new offsets.
static void merge_hals(CLParser* optionsParser, AlignmentPtr out_alignment, const vector<string>& in_paths,
                       const unordered_set<string>& ignore, bool progress) {

    // keep track of where we are in the output    
    vector<size_t> top_offsets(out_alignment->getChildNames(out_alignment->getRootName()).size(), 0);
    size_t bot_offset = 0;
    
    for (size_t i = 0; i < in_paths.size(); ++i) {
        AlignmentConstPtr in_alignment(openHalAlignment(in_paths[i], optionsParser, READ_ACCESS));
        const Genome* in_root = in_alignment->openGenome(in_alignment->getRootName());
        Genome* out_root = out_alignment->openGenome(in_alignment->getRootName());
        assert(in_root->getName() == out_root->getName());
        size_t in_root_degree = in_root->getNumChildren();
        size_t out_root_degree = out_root->getNumChildren();
        // the children that are merged
        vector<string> in_child_names;
        for (const string& in_child_name : in_alignment->getChildNames(in_root->getName())) {
            if (!ignore.count(in_child_name)) {
                in_child_names.push_back(in_child_name);
            }
        }
        vector<const Genome*> in_genomes = {in_root};
        for (const string& in_child_name : in_child_names) {
            in_genomes.push_back(in_alignment->openGenome(in_child_name));
        }

        // copy the dna sequence by sequence
        for (const Genome* in_genome : in_genomes) {
            if (progress) {
                cerr << "[halMergeChroms]: copying dna for " << in_genome->getName() << " from " << in_paths[i] << endl;
            }
            Genome* out_genome = out_alignment->openGenome(in_genome->getName());
            for (SequenceIteratorPtr in_si = in_genome->getSequenceIterator(); !in_si->atEnd(); in_si->toNext()) {
                const Sequence* in_sequence = in_si->getSequence();
                string out_seq_name = in_genome->getParent() ? in_sequence->getName() : anc_seq_name(in_sequence->getName(), i);
                Sequence* out_sequence = out_genome->getSequence(out_seq_name);
                DnaIteratorPtr in_di = in_sequence->getDnaIterator(0);
                DnaIteratorPtr out_di = out_sequence->getDnaIterator(0);
                assert(in_sequence->getSequenceLength() == out_sequence->getSequenceLength());
                string dna;
                in_sequence->getString(dna);
                out_sequence->setString(dna);
            }
        }

        // make a child index map (in -> out) for the root genome, NO_CHILD for the children left out
        // assume : all genomes in in_genome present in out_genome
        vector<size_t> in_ci_to_out_ci(in_root->getNumChildren(), NO_CHILD);
        for (const string& in_child_name : in_child_names) {
            in_ci_to_out_ci.at(in_root->getChildIndex(in_alignment->openGenome(in_child_name))) =
                out_root->getChildIndex(out_alignment->openGenome(in_child_name));
        }

        // copy over the bottom segments of the root
        if (progress) {
            cerr << "[halMergeChroms]: copying bottom segments for " << in_root->getName() << " from " << in_paths[i]
                 << " with bseg offset " << bot_offset << endl;
        }
        BottomSegmentIteratorPtr in_bi = in_root->getBottomSegmentIterator(0);
        BottomSegmentIteratorPtr out_bi = out_root->getBottomSegmentIterator(bot_offset);
        for (;!in_bi->atEnd(); in_bi->toRight(), out_bi->toRight()) {
            // set the segment in the root genome
            assert(out_bi->bseg()->getArrayIndex() == in_bi->bseg()->getArrayIndex() + bot_offset);
            assert(out_bi->bseg()->getNumChildren() >= in_child_names.size());
            out_bi->bseg()->setTopParseIndex(NULL_INDEX);
            // determine the sequence-relative coordinate in the input
            const Sequence* in_sequence = in_bi->bseg()->getSequence();
            int64_t in_start_coord = in_bi->bseg()->getStartPosition() - in_sequence->getStartPosition();
            assert(in_start_coord >= 0 && in_start_coord < in_sequence->getSequenceLength());
            // set the sequence relative coordinate in the output
            const Sequence* out_sequence = out_root->getSequence(anc_seq_name(in_sequence->getName(), i));
            int64_t out_start_coord = out_sequence->getStartPosition() + in_start_coord;
            assert(out_start_coord >= 0 && out_start_coord < out_root->getSequenceLength());
            out_bi->bseg()->setCoordinates(out_start_coord, in_bi->bseg()->getLength());
            // set the segment in the child genomes
            for (size_t out_ci = 0; out_ci < out_root_degree; ++out_ci) {
                out_bi->bseg()->setChildIndex(out_ci,  NULL_INDEX);
            }
            for (size_t in_ci = 0; in_ci < in_root_degree; ++in_ci) {
                size_t out_ci = in_ci_to_out_ci.at(in_ci);
                if (out_ci == NO_CHILD) {
                    continue;
                }
                assert(out_ci < out_bi->bseg()->getNumChildren());
                if (in_bi->bseg()->hasChild(in_ci)) {
                    out_bi->bseg()->setChildIndex(out_ci,  in_bi->bseg()->getChildIndex(in_ci) + top_offsets[out_ci]);
                    out_bi->bseg()->setChildReversed(out_ci, in_bi->bseg()->getChildReversed(in_ci));
                }
            }
        }

        // for every child genome, copy over the top segments
        for (const string& in_child_name : in_child_names) {
            if (progress) { 
                cerr << "[halMergeChroms]: copying top segments for " << in_child_name << " from " << in_paths[i] << endl;
            }
            const Genome* in_child = in_alignment->openGenome(in_child_name);
            Genome* out_child = out_alignment->openGenome(in_child_name);
            
            size_t in_ci = in_root->getChildIndex(in_child);
            size_t out_ci = in_ci_to_out_ci[in_ci];
            size_t top_offset = top_offsets[out_ci];
            TopSegmentIteratorPtr in_ti = in_child->getTopSegmentIterator(0);
            TopSegmentIteratorPtr out_ti = out_child->getTopSegmentIterator(top_offsets[out_ci]);

            for (;!in_ti->atEnd(); in_ti->toRight(), out_ti->toRight()) {
                // set the segment in the child genome
                assert(out_ti->tseg()->getArrayIndex() == in_ti->tseg()->getArrayIndex() + top_offset);
                if (in_ti->tseg()->hasParent()) {
                    out_ti->tseg()->setParentIndex(in_ti->tseg()->getParentIndex() + bot_offset);
                    out_ti->tseg()->setParentReversed(in_ti->tseg()->getParentReversed());
                } else {
                    out_ti->tseg()->setParentIndex(NULL_INDEX);
                }
                out_ti->tseg()->setBottomParseIndex(NULL_INDEX);
                // determine the sequence-relative coordinate in the input
                const Sequence* in_sequence = in_ti->tseg()->getSequence();
                int64_t in_start_coord = in_ti->tseg()->getStartPosition() - in_sequence->getStartPosition();
                // set the sequence relative coordinate in the output
                const Sequence* out_sequence = out_child->getSequence(in_sequence->getName());
                int64_t out_start_coord = out_sequence->getStartPosition() + in_start_coord;
                out_ti->tseg()->setCoordinates(out_start_coord, in_ti->tseg()->getLength());
                // set the paralogy edge
                if (in_ti->tseg()->hasNextParalogy()) {
                    out_ti->tseg()->setNextParalogyIndex(in_ti->tseg()->getNextParalogyIndex() + top_offset);
                } else {
                    out_ti->tseg()->setNextParalogyIndex(NULL_INDEX);
                }
            }
        }

        // update the offsets to move past the current alignment in all genomes
        bot_offset += in_root->getNumBottomSegments();
        for (const string& in_child_name : in_child_names) {
            const Genome* in_child = in_alignment->openGenome(in_child_name);
            size_t in_ci = in_root->getChildIndex(in_child);
            size_t out_ci = in_ci_to_out_ci[in_ci];
            top_offsets[out_ci] += in_child->getNumTopSegments();
        }
    }
}

/*
 * The fast path, for HDF5 HALs (what cactus writes).
 *
 * Each input's part of a genome lands in one contiguous stretch of the merged genome: its DNA right after
 * the previous inputs' DNA, its segments right after theirs.  So the merged arrays are the input arrays
 * laid end to end, with each record's coordinates and indexes moved by a constant for that input, and the
 * root's child columns put in the merged root's order.
 *
 * merge_hals() above does this a base and a segment at a time through the HAL API, and HDF5 compresses
 * every chunk of the output in turn, on one thread: that compression is most of its time.  Here, once the
 * API has laid out the merged genomes, their DNA, top and bottom arrays are filled straight through HDF5.
 * Chunks are read and written as they are stored (H5Dread_chunk, H5Dwrite_chunk), and compressed and
 * decompressed here, on --threads threads, with the codec of the dataset they belong to.  The arrays end
 * up holding exactly what merge_hals() writes.
 */

// HAL's own lz4 and zstd filters (hal/api/hdf5_impl/hdf5Filters.h, which isn't among HAL's API headers)
static const H5Z_filter_t HAL_FILTER_LZ4 = 32004;
static const H5Z_filter_t HAL_FILTER_ZSTD = 32015;

// aim for this much uncompressed data in each batch of chunks handed to the threads.  A genome's array from
// one input is often only a few times this, and the reading, compressing and writing of an array only
// overlap from one batch to the next: 8 MB was faster than 4, 16 or 64 merging two HPRC chromosomes
static const size_t BATCH_BYTES = 8 * 1024 * 1024;

// Threads working through a queue of tasks.  One thread (the one that made the pool) queues the tasks and
// makes all the HDF5 calls, which HDF5 needs, and while it waits for some of the tasks it runs those of them
// not yet started.  Work can be queued without waiting for it, so that the files are read and written while
// the other threads compress.
class ThreadPool {
public:
    // tasks queued together, to be waited for together
    struct Group {
        size_t left = 0;  // tasks not yet done (guarded by the pool's mutex)
        exception_ptr error;
    };
    typedef shared_ptr<Group> GroupPtr;

    explicit ThreadPool(size_t threads) : _threads(max((size_t)1, threads)) {
        for (size_t i = 1; i < _threads; ++i) {
            _workers.emplace_back([this]() { work(); });
        }
    }

    ~ThreadPool() {
        {
            lock_guard<mutex> guard(_mutex);
            _stop = true;
        }
        _wake.notify_all();
        for (thread& t : _workers) {
            t.join();
        }
    }

    // queue fn(begin, end) over [0, n), in blocks of at least min_block, without waiting.  fn, and whatever
    // it refers to, has to last until the group is waited for
    GroupPtr submit(size_t n, size_t min_block, function<void(size_t, size_t)> fn) {
        GroupPtr group = make_shared<Group>();
        size_t block = max(max((size_t)1, min_block), (n + 8 * _threads - 1) / (8 * _threads));
        auto shared_fn = make_shared<function<void(size_t, size_t)>>(std::move(fn));
        {
            lock_guard<mutex> guard(_mutex);
            for (size_t begin = 0; begin < n; begin += block) {
                _queue.push_back(Task{group, shared_fn, begin, min(n, begin + block)});
                ++group->left;
            }
        }
        _wake.notify_all();
        return group;
    }

    // wait for a group's tasks, doing those not yet started.  Only that group's: the thread waiting is the
    // one that reads and writes the file, which the others' compressing should not hold up
    void wait(const GroupPtr& group) {
        unique_lock<mutex> lock(_mutex);
        while (group->left > 0) {
            auto it = find_if(_queue.begin(), _queue.end(), [&](const Task& t) { return t.group == group; });
            if (it != _queue.end()) {
                Task task = std::move(*it);
                _queue.erase(it);
                lock.unlock();
                execute(task);
                lock.lock();
            } else {
                _done.wait(lock);
            }
        }
        if (group->error) {
            rethrow_exception(group->error);
        }
    }

    // fn(begin, end) over [0, n), waiting for it all
    void run(size_t n, size_t min_block, function<void(size_t, size_t)> fn) {
        wait(submit(n, min_block, std::move(fn)));
    }

    size_t threads() const {
        return _threads;
    }

private:
    struct Task {
        GroupPtr group;
        shared_ptr<function<void(size_t, size_t)>> fn;
        size_t begin, end;
    };

    void work() {
        unique_lock<mutex> lock(_mutex);
        while (true) {
            _wake.wait(lock, [this]() { return _stop || !_queue.empty(); });
            if (_queue.empty()) {
                return;
            }
            Task task = std::move(_queue.front());
            _queue.pop_front();
            lock.unlock();
            execute(task);
            lock.lock();
        }
    }

    void execute(Task& task) {
        exception_ptr error;
        try {
            (*task.fn)(task.begin, task.end);
        } catch (...) {
            error = current_exception();
        }
        lock_guard<mutex> guard(_mutex);
        if (error && !task.group->error) {
            task.group->error = error;
        }
        if (--task.group->left == 0) {
            _done.notify_all();
        }
    }

    size_t _threads;
    vector<thread> _workers;
    deque<Task> _queue;
    mutex _mutex;
    condition_variable _wake;
    condition_variable _done;
    bool _stop = false;
};

// bytes that are not zeroed when they're grown: they're always written before they're read
class Bytes {
public:
    char* data() {
        return _data.get();
    }
    const char* data() const {
        return _data.get();
    }
    size_t size() const {
        return _size;
    }
    // keeps the first min(n, size()) bytes
    void resize(size_t n) {
        grow(n, true);
    }
    // n bytes, whose contents are not kept
    void reset(size_t n) {
        grow(n, false);
    }
private:
    void grow(size_t n, bool keep) {
        if (n > _capacity) {
            size_t capacity = max(n, _capacity + _capacity / 2);
            unique_ptr<char[]> bigger(new char[capacity]);
            if (keep && _size > 0) {
                memcpy(bigger.get(), _data.get(), _size);
            }
            _data = std::move(bigger);
            _capacity = capacity;
        }
        _size = n;
    }
    unique_ptr<char[]> _data;
    size_t _size = 0;
    size_t _capacity = 0;
};

// The filter a dataset's chunks are stored with.  Its output is what gets stored, so it has to do what
// HDF5's deflate filter and HAL's lz4 and zstd filters do.
struct ChunkCodec {
    enum Kind { NONE, DEFLATE, LZ4, ZSTD };
    Kind kind = NONE;
    int level = 0;

    // compress a chunk as the filter would
    void encode(const char* raw, size_t raw_size, Bytes& out) const {
        if (kind == NONE) {
            out.reset(raw_size);
            memcpy(out.data(), raw, raw_size);
        } else if (kind == DEFLATE) {
            // as H5Z__filter_deflate: compress2() into a compressBound() buffer
            uLongf out_size = compressBound(raw_size);
            out.reset(out_size);
            if (compress2((Bytef*)out.data(), &out_size, (const Bytef*)raw, raw_size, level) != Z_OK) {
                throw hal_exception("deflate failed");
            }
            out.resize(out_size);
        } else if (kind == LZ4) {
            // as HAL's lz4 filter: the uncompressed size in 4 big-endian bytes, then the lz4 block
            int bound = LZ4_compressBound((int)raw_size);
            out.reset(4 + bound);
            out.data()[0] = (char)((raw_size >> 24) & 0xFF);
            out.data()[1] = (char)((raw_size >> 16) & 0xFF);
            out.data()[2] = (char)((raw_size >> 8) & 0xFF);
            out.data()[3] = (char)(raw_size & 0xFF);
            int n = level > 0 ? LZ4_compress_HC(raw, out.data() + 4, (int)raw_size, bound, level)
                : LZ4_compress_default(raw, out.data() + 4, (int)raw_size, bound);
            if (n <= 0) {
                throw hal_exception("lz4 compression failed");
            }
            out.resize(4 + n);
        } else {
            // as HAL's zstd filter: one zstd frame
            size_t bound = ZSTD_compressBound(raw_size);
            out.reset(bound);
            size_t n = ZSTD_compress(out.data(), bound, raw, raw_size, level);
            if (ZSTD_isError(n)) {
                throw hal_exception(string("zstd compression failed: ") + ZSTD_getErrorName(n));
            }
            out.resize(n);
        }
    }

    // decompress a stored chunk into raw, which holds a whole chunk
    void decode(const char* stored, size_t stored_size, uint32_t filter_mask, char* raw, size_t raw_size) const {
        if (kind == NONE || (filter_mask & 1)) {
            // stored as is (an optional filter can decline a chunk, which sets its bit in the mask)
            if (stored_size != raw_size) {
                throw hal_exception("unfiltered chunk of " + to_string(stored_size) + " bytes where " +
                                    to_string(raw_size) + " were expected");
            }
            memcpy(raw, stored, raw_size);
        } else if (kind == DEFLATE) {
            uLongf n = raw_size;
            if (uncompress((Bytef*)raw, &n, (const Bytef*)stored, stored_size) != Z_OK || n != raw_size) {
                throw hal_exception("inflate failed");
            }
        } else if (kind == LZ4) {
            if (stored_size < 4) {
                throw hal_exception("lz4 chunk too short");
            }
            const unsigned char* s = (const unsigned char*)stored;
            size_t original = ((size_t)s[0] << 24) | ((size_t)s[1] << 16) | ((size_t)s[2] << 8) | (size_t)s[3];
            if (original != raw_size ||
                LZ4_decompress_safe(stored + 4, raw, (int)(stored_size - 4), (int)raw_size) != (int)raw_size) {
                throw hal_exception("lz4 decompression failed");
            }
        } else {
            size_t n = ZSTD_decompress(raw, raw_size, stored, stored_size);
            if (ZSTD_isError(n) || n != raw_size) {
                throw hal_exception("zstd decompression failed");
            }
        }
    }
};

// One of a genome's arrays, opened straight through HDF5
struct RawArray {
    string path;
    hid_t dset = -1;
    hid_t type = -1;
    hsize_t size = 0;     // elements
    size_t elem = 0;      // bytes in an element
    hsize_t chunk = 0;    // elements in a chunk; 0 if the dataset isn't chunked
    bool direct = false;  // its chunks can be moved as they are stored, compressed with codec
    ChunkCodec codec;

    RawArray(hid_t file, const string& path) : path(path) {
        dset = H5Dopen2(file, path.c_str(), H5P_DEFAULT);
        if (dset < 0) {
            throw hal_exception("unable to open " + path);
        }
        type = H5Dget_type(dset);
        elem = H5Tget_size(type);
        hid_t space = H5Dget_space(dset);
        int rank = H5Sget_simple_extent_ndims(space);
        if (rank == 1) {
            H5Sget_simple_extent_dims(space, &size, NULL);
        }
        H5Sclose(space);
        if (rank != 1) {
            throw hal_exception(path + " is not 1-dimensional");
        }
        hid_t dcpl = H5Dget_create_plist(dset);
        if (dcpl < 0) {
            throw hal_exception("unable to get the properties of " + path);
        }
        if (H5Pget_layout(dcpl) == H5D_CHUNKED) {
            int nfilters = H5Pget_nfilters(dcpl);
            if (H5Pget_chunk(dcpl, 1, &chunk) < 0 || nfilters < 0) {
                H5Pclose(dcpl);
                throw hal_exception("unable to get the chunking of " + path);
            }
            direct = nfilters <= 1;
            if (nfilters == 1) {
                unsigned flags = 0, config = 0;
                unsigned values[8] = {0};
                size_t nvalues = 8;
                H5Z_filter_t filter = H5Pget_filter2(dcpl, 0, &flags, &nvalues, values, 0, NULL, &config);
                if (filter == H5Z_FILTER_DEFLATE) {
                    codec.kind = ChunkCodec::DEFLATE;
                    codec.level = nvalues > 0 ? (int)values[0] : Z_DEFAULT_COMPRESSION;
                } else if (filter == HAL_FILTER_LZ4) {
                    codec.kind = ChunkCodec::LZ4;
                    codec.level = nvalues > 1 ? (int)values[1] : 0;
                } else if (filter == HAL_FILTER_ZSTD) {
                    codec.kind = ChunkCodec::ZSTD;
                    codec.level = nvalues > 0 ? (int)values[0] : ZSTD_CLEVEL_DEFAULT;
                } else {
                    // a filter we can't run here: let HDF5 run it
                    direct = false;
                }
            }
        }
        H5Pclose(dcpl);
    }

    ~RawArray() {
        if (type >= 0) {
            H5Tclose(type);
        }
        if (dset >= 0) {
            H5Dclose(dset);
        }
    }

    // close the dataset, reporting a failure (the destructor can't)
    void close() {
        H5Tclose(type);
        type = -1;
        herr_t ret = H5Dclose(dset);
        dset = -1;
        if (ret < 0) {
            throw hal_exception("error closing " + path);
        }
    }

    size_t chunk_bytes() const {
        return chunk * elem;
    }

    // byte offset of a member of the (compound) element type
    size_t member_offset(const char* name) const {
        int i = H5Tget_member_index(type, name);
        if (i < 0) {
            throw hal_exception(path + " has no member " + name);
        }
        return H5Tget_member_offset(type, (unsigned)i);
    }

    // read or write elements [start, start + count) through HDF5, as any HAL tool does
    void io(bool write, hsize_t start, hsize_t count, char* buf) {
        hid_t file_space = H5Dget_space(dset);
        hid_t mem_space = H5Screate_simple(1, &count, NULL);
        H5Sselect_hyperslab(file_space, H5S_SELECT_SET, &start, NULL, &count, NULL);
        herr_t ret = write ? H5Dwrite(dset, type, mem_space, file_space, H5P_DEFAULT, buf)
            : H5Dread(dset, type, mem_space, file_space, H5P_DEFAULT, buf);
        H5Sclose(mem_space);
        H5Sclose(file_space);
        if (ret < 0) {
            throw hal_exception(string("error ") + (write ? "writing " : "reading ") + path);
        }
    }

    RawArray(const RawArray&) = delete;
    RawArray& operator=(const RawArray&) = delete;
};

// chunks to put in a batch
static size_t batch_chunks(const RawArray& a) {
    return max((size_t)1, BATCH_BYTES / max((size_t)1, a.chunk_bytes()));
}

// a batch of chunks read from an array
struct ReadBatch {
    hsize_t count = 0;            // elements
    vector<Bytes> stored;         // its chunks as they are stored
    vector<uint32_t> masks;       // their filter masks
    Bytes raw;                    // its chunks decompressed
    ThreadPool::GroupPtr group;   // decompressing them
};

// a batch of chunks to write to an array
struct WriteBatch {
    hsize_t start = 0;            // its first element
    size_t num_chunks = 0;
    Bytes raw;                    // its chunks
    vector<Bytes> encoded;        // compressed
    ThreadPool::GroupPtr group;   // compressing them
};

// What the copies share: the threads, and the buffers, which are kept from one array to the next so that
// they're only allocated once
struct Workspace {
    explicit Workspace(size_t threads) : pool(threads) {
    }
    ReadBatch read[2];
    Bytes staging;
    WriteBatch write[2];
    // last, so that it is destroyed first: its threads finish whatever is queued before the buffers go
    ThreadPool pool;
};

// wait for whatever a batch is still doing, for its buffers to be used again or let go
template<typename Batch>
static void settle(ThreadPool& pool, Batch& b) {
    if (b.group) {
        ThreadPool::GroupPtr group = b.group;
        b.group.reset();
        try {
            pool.wait(group);
        } catch (...) {
        }
    }
}

// Reads an array front to back, a batch of whole chunks at a time.  While the caller works on one batch,
// the next has been read and is being decompressed.
class ArrayReader {
public:
    ArrayReader(RawArray& array, Workspace& ws) : _a(array), _pool(ws.pool), _batches(ws.read) {
    }

    ~ArrayReader() {
        // a batch read ahead may still be decompressing
        settle(_pool, _batches[0]);
        settle(_pool, _batches[1]);
    }

    // the next batch: returns how many elements it holds (0 at the end) and points data at them, where they
    // stay until the next call.  (The rest of the last chunk may follow them.)
    size_t next(const char*& data) {
        if (!_started) {
            start(_batches[0]);
            _started = true;
        } else {
            _current ^= 1;
        }
        ReadBatch& b = _batches[_current];
        if (b.group) {
            ThreadPool::GroupPtr group = b.group;
            b.group.reset();
            _pool.wait(group);
        }
        // read ahead, into the batch the caller is done with
        start(_batches[_current ^ 1]);
        data = b.raw.data();
        return b.count;
    }

private:
    // read the next batch's chunks into b, and queue their decompression
    void start(ReadBatch& b) {
        b.count = 0;
        if (_read >= _a.size) {
            return;
        }
        if (!_a.direct || _a.chunk == 0) {
            hsize_t count = min(_a.size - _read, (hsize_t)max((size_t)1, BATCH_BYTES / _a.elem));
            b.raw.reset(count * _a.elem);
            _a.io(false, _read, count, b.raw.data());
            b.count = count;
            _read += count;
            return;
        }
        size_t chunk_bytes = _a.chunk_bytes();
        size_t num_chunks = min((hsize_t)batch_chunks(_a), (_a.size - _read + _a.chunk - 1) / _a.chunk);
        if (b.stored.size() < num_chunks) {
            b.stored.resize(num_chunks);
            b.masks.resize(num_chunks);
        }
        // the file is read here, on the one thread that calls HDF5
        for (size_t i = 0; i < num_chunks; ++i) {
            hsize_t offset = _read + i * _a.chunk;
            hsize_t stored_size = 0;
            if (H5Dget_chunk_storage_size(_a.dset, &offset, &stored_size) < 0) {
                throw hal_exception("error finding chunk at " + to_string(offset) + " of " + _a.path);
            }
            // a chunk never written holds only the fill value, 0
            b.stored[i].reset(stored_size);
            b.masks[i] = 0;
            if (stored_size > 0) {
#if defined(H5Dread_chunk_vers) && H5Dread_chunk_vers > 1
                // HDF5 2 has H5Dread_chunk take the size of the buffer
                size_t buf_size = stored_size;
                herr_t ret = H5Dread_chunk(_a.dset, H5P_DEFAULT, &offset, &b.masks[i], b.stored[i].data(), &buf_size);
#else
                herr_t ret = H5Dread_chunk(_a.dset, H5P_DEFAULT, &offset, &b.masks[i], b.stored[i].data());
#endif
                if (ret < 0) {
                    throw hal_exception("error reading chunk at " + to_string(offset) + " of " + _a.path);
                }
            }
        }
        b.raw.reset(num_chunks * chunk_bytes);
        const ChunkCodec& codec = _a.codec;
        b.group = _pool.submit(num_chunks, 1, [&b, &codec, chunk_bytes](size_t begin, size_t end) {
                for (size_t i = begin; i < end; ++i) {
                    char* raw = b.raw.data() + i * chunk_bytes;
                    if (b.stored[i].size() == 0) {
                        memset(raw, 0, chunk_bytes);
                    } else {
                        codec.decode(b.stored[i].data(), b.stored[i].size(), b.masks[i], raw, chunk_bytes);
                    }
                }
            });
        b.count = min(_a.size - _read, (hsize_t)num_chunks * _a.chunk);
        _read += b.count;
    }

    RawArray& _a;
    ThreadPool& _pool;
    ReadBatch* _batches;  // two of them
    hsize_t _read = 0;    // elements read from the file
    int _current = 0;     // the batch the caller has
    bool _started = false;
};

// Writes an array front to back.  Elements are appended to a staging buffer, from which whole chunks are
// taken a batch at a time to be compressed, and while one batch is compressed the one before it is written.
class ArrayWriter {
public:
    ArrayWriter(RawArray& array, Workspace& ws) : _a(array), _pool(ws.pool), _buf(ws.staging), _batches(ws.write) {
        _buf.reset(0);
    }

    ~ArrayWriter() {
        // a batch may still be compressing
        settle(_pool, _batches[0]);
        settle(_pool, _batches[1]);
    }

    // room for n more elements, to be filled in before the next call
    char* append(size_t n) {
        if (_staged * _a.elem >= BATCH_BYTES) {
            flush(false);
        }
        if (_taken + _staged + n > _a.size) {
            throw hal_exception("more elements than " + _a.path + " holds");
        }
        size_t at = _staged * _a.elem;
        _staged += n;
        _buf.resize(_staged * _a.elem);
        return _buf.data() + at;
    }

    // write what's left, after checking it fills the array
    void finish() {
        if (_taken + _staged != _a.size) {
            throw hal_exception(to_string(_taken + _staged) + " elements written to " + _a.path + ", which holds " +
                                to_string(_a.size));
        }
        flush(true);
        WriteBatch& last = _batches[_next ^ 1];
        if (last.group) {
            write(last);
        }
    }

private:
    // queue the compression of the whole chunks staged (and with last, of the partial chunk at the end too),
    // and write the batch queued before them
    void flush(bool last) {
        if (!_a.direct || _a.chunk == 0) {
            if (_staged > 0) {
                _a.io(true, _taken, _staged, _buf.data());
                _taken += _staged;
                _staged = 0;
            }
            return;
        }
        size_t chunk_bytes = _a.chunk_bytes();
        size_t num_chunks = _staged / _a.chunk + (last && _staged % _a.chunk ? 1 : 0);
        if (num_chunks == 0) {
            return;
        }
        size_t taken = min(_staged, (size_t)(num_chunks * _a.chunk));
        WriteBatch& b = _batches[_next];
        // the batch takes the staging buffer; what's staged past its chunks goes back into another
        swap(b.raw, _buf);
        size_t rest = (_staged - taken) * _a.elem;
        _buf.reset(rest);
        if (rest > 0) {
            memcpy(_buf.data(), b.raw.data() + taken * _a.elem, rest);
        }
        size_t padded = num_chunks * chunk_bytes;
        if (padded > taken * _a.elem) {
            // HDF5 stores the last chunk whole, past the end of the array, padded with the fill value
            b.raw.resize(padded);
            memset(b.raw.data() + taken * _a.elem, 0, padded - taken * _a.elem);
        }
        b.start = _taken;
        b.num_chunks = num_chunks;
        if (b.encoded.size() < num_chunks) {
            b.encoded.resize(num_chunks);
        }
        const ChunkCodec& codec = _a.codec;
        b.group = _pool.submit(num_chunks, 1, [&b, &codec, chunk_bytes](size_t begin, size_t end) {
                for (size_t i = begin; i < end; ++i) {
                    codec.encode(b.raw.data() + i * chunk_bytes, chunk_bytes, b.encoded[i]);
                }
            });
        _taken += taken;
        _staged -= taken;
        WriteBatch& previous = _batches[_next ^ 1];
        if (previous.group) {
            write(previous);
        }
        _next ^= 1;
    }

    // wait for a batch's compression and write its chunks, in order
    void write(WriteBatch& b) {
        ThreadPool::GroupPtr group = b.group;
        b.group.reset();
        _pool.wait(group);
        for (size_t i = 0; i < b.num_chunks; ++i) {
            hsize_t offset = b.start + i * _a.chunk;
            if (H5Dwrite_chunk(_a.dset, H5P_DEFAULT, 0, &offset, b.encoded[i].size(), b.encoded[i].data()) < 0) {
                throw hal_exception("error writing chunk at " + to_string(offset) + " of " + _a.path);
            }
        }
    }

    RawArray& _a;
    ThreadPool& _pool;
    Bytes& _buf;            // the staging buffer
    WriteBatch* _batches;   // two of them
    hsize_t _taken = 0;     // elements taken from staging into batches (always whole chunks until the end)
    size_t _staged = 0;     // elements in _buf
    int _next = 0;          // the batch to fill next; the other may be compressing
};

static inline int64_t get_i64(const char* p) {
    int64_t v;
    memcpy(&v, p, sizeof(v));
    return v;
}

static inline void put_i64(char* p, int64_t v) {
    memcpy(p, &v, sizeof(v));
}

// Appends bases, as HAL packs them (two to a byte, the first in the high nibble), to a DNA array,
// whatever the nibble each input starts on in the merged genome
class DnaAppender {
public:
    DnaAppender(ArrayWriter& writer, ThreadPool& pool) : _w(writer), _pool(pool) {
        // HAL only writes the codes of acgtnACGTN.  merge_hals() would refuse any other while setting it
        // again, so it is refused here too.
        for (int c = 0; c < 16; ++c) {
            _valid_nibble[c] = isNucleotide(dnaUnpackMap[c]);
        }
        for (int b = 0; b < 256; ++b) {
            _valid_byte[b] = _valid_nibble[b >> 4] && _valid_nibble[b & 0xF];
        }
    }

    // append bases packed in, starting at the high nibble of in[0]
    void append(const char* in, size_t bases, const string& source) {
        if (bases == 0) {
            return;
        }
        const unsigned char* u = (const unsigned char*)in;
        size_t whole = bases / 2;
        atomic<bool> valid(true);
        if (_pending < 0) {
            // on a byte boundary: the bytes are as they were
            char* out = _w.append(whole);
            _pool.run(whole, 1 << 20, [&](size_t begin, size_t end) {
                    for (size_t i = begin; i < end; ++i) {
                        if (!_valid_byte[u[i]]) {
                            valid = false;
                        }
                    }
                    memcpy(out + begin, in + begin, end - begin);
                });
        } else {
            // half a byte in: each byte takes the low nibble of one input byte and the high nibble of the next
            size_t full = (bases + 1) / 2;
            char* out = _w.append(full);
            unsigned pending = (unsigned)_pending;
            _pool.run(full, 1 << 20, [&](size_t begin, size_t end) {
                    for (size_t k = begin; k < end; ++k) {
                        if (k < whole && !_valid_byte[u[k]]) {
                            valid = false;
                        }
                        unsigned high = k == 0 ? pending : (u[k - 1] & 0xF);
                        out[k] = (char)((high << 4) | (u[k] >> 4));
                    }
                });
        }
        if (!valid || ((bases & 1) && !_valid_nibble[u[whole] >> 4])) {
            throw hal_exception("invalid base in the DNA of " + source);
        }
        if (_pending < 0) {
            _pending = (bases & 1) ? (u[whole] >> 4) : -1;
        } else {
            _pending = (bases & 1) ? -1 : (u[whole - 1] & 0xF);
        }
    }

    // the last base, if it's alone in its byte (the other nibble stays 0)
    void finish() {
        if (_pending >= 0) {
            _w.append(1)[0] = (char)(_pending << 4);
            _pending = -1;
        }
    }

private:
    ArrayWriter& _w;
    ThreadPool& _pool;
    int _pending = -1;  // a base waiting for the low half of its byte
    bool _valid_nibble[16];
    bool _valid_byte[256];
};

// Where an input's part of a genome goes in the merged genome
struct GenomePart {
    size_t file = 0;
    hal_size_t length = 0;
    hal_size_t num_top = 0;
    hal_size_t num_bottom = 0;
    hal_size_t dna_offset = 0;
    hal_size_t top_offset = 0;
    hal_size_t bottom_offset = 0;
};

struct GenomePlan {
    string name;
    vector<GenomePart> parts;  // in input order
    hal_size_t length = 0;
    hal_size_t num_top = 0;
    hal_size_t num_bottom = 0;

    // the part from an input, or NULL if the input lacks the genome
    const GenomePart* find(size_t file) const {
        for (const GenomePart& p : parts) {
            if (p.file == file) {
                return &p;
            }
        }
        return NULL;
    }
    // the part from an input, which has to have the genome
    const GenomePart& part(size_t file) const {
        const GenomePart* p = find(file);
        if (p == NULL) {
            throw hal_exception(name + " is not in input " + to_string(file));
        }
        return *p;
    }
};

struct MergePlan {
    // the root, then its children in the merged root's child order
    vector<GenomePlan> genomes;
    // for each input, the merged child index of each of its root's children (NO_CHILD if it's left out)
    vector<vector<size_t>> child_map;
};

// Work out where each input goes, and check the merged alignment the API laid out agrees
static MergePlan make_plan(CLParser* optionsParser, AlignmentPtr out_alignment, const vector<string>& in_paths,
                           const unordered_set<string>& ignore) {
    MergePlan plan;
    const Genome* out_root = out_alignment->openGenome(out_alignment->getRootName());
    vector<string> child_names = out_alignment->getChildNames(out_root->getName());
    plan.genomes.resize(1 + child_names.size());
    plan.genomes[0].name = out_root->getName();
    unordered_map<string, size_t> genome_index = {{out_root->getName(), 0}};
    for (const string& name : child_names) {
        size_t i = 1 + out_root->getChildIndex(out_alignment->openGenome(name));
        plan.genomes.at(i).name = name;
        genome_index[name] = i;
    }

    plan.child_map.resize(in_paths.size());
    for (size_t f = 0; f < in_paths.size(); ++f) {
        AlignmentConstPtr in_alignment(openHalAlignment(in_paths[f], optionsParser, READ_ACCESS));
        const Genome* in_root = in_alignment->openGenome(in_alignment->getRootName());
        vector<const Genome*> in_genomes = {in_root};
        for (const string& name : in_alignment->getChildNames(in_root->getName())) {
            if (!ignore.count(name)) {
                in_genomes.push_back(in_alignment->openGenome(name));
            }
        }
        plan.child_map[f].assign(in_root->getNumChildren(), NO_CHILD);
        for (const Genome* in_genome : in_genomes) {
            size_t g = genome_index.at(in_genome->getName());
            GenomePlan& genome = plan.genomes[g];
            GenomePart part;
            part.file = f;
            part.length = in_genome->getSequenceLength();
            part.num_top = in_genome->getNumTopSegments();
            part.num_bottom = in_genome->getNumBottomSegments();
            part.dna_offset = genome.length;
            part.top_offset = genome.num_top;
            part.bottom_offset = genome.num_bottom;
            genome.length += part.length;
            genome.num_top += part.num_top;
            genome.num_bottom += part.num_bottom;
            genome.parts.push_back(part);
            if (g > 0) {
                plan.child_map[f][in_root->getChildIndex(in_genome)] = g - 1;
            }
            // the merged genome should have this input's sequences right where the arrays will put them
            if (in_genome->getNumSequences() > 0) {
                const Sequence* in_seq = in_genome->getSequenceIterator()->getSequence();
                const Genome* out_genome = out_alignment->openGenome(in_genome->getName());
                const Sequence* out_seq =
                    out_genome->getSequence(g == 0 ? anc_seq_name(in_seq->getName(), f) : in_seq->getName());
                if (out_seq == NULL ||
                    out_seq->getStartPosition() != (hal_index_t)part.dna_offset + in_seq->getStartPosition() ||
                    out_seq->getTopSegmentArrayIndex() != (hal_index_t)part.top_offset + in_seq->getTopSegmentArrayIndex() ||
                    out_seq->getBottomSegmentArrayIndex() !=
                    (hal_index_t)part.bottom_offset + in_seq->getBottomSegmentArrayIndex()) {
                    throw hal_exception("merged layout of " + in_genome->getName() + " from " + in_paths[f] +
                                        " is not where it was expected");
                }
            }
        }
    }

    for (GenomePlan& genome : plan.genomes) {
        const Genome* out_genome = out_alignment->openGenome(genome.name);
        if (out_genome->getSequenceLength() != genome.length || out_genome->getNumTopSegments() != genome.num_top ||
            out_genome->getNumBottomSegments() != genome.num_bottom) {
            throw hal_exception("merged dimensions of " + genome.name + " are not the sum of the inputs'");
        }
    }
    return plan;
}

static void copy_dna(const GenomePlan& genome, hid_t out_file, const vector<hid_t>& in_files,
                     const vector<string>& in_paths, Workspace& ws) {
    string path = "/" + genome.name + "/DNA_ARRAY";
    RawArray out(out_file, path);
    if (out.elem != 1 || out.size != (genome.length + 1) / 2) {
        throw hal_exception(path + " is not the size of " + to_string(genome.length) + " bases");
    }
    ArrayWriter writer(out, ws);
    DnaAppender dna(writer, ws.pool);
    const char* buf = NULL;
    for (const GenomePart& part : genome.parts) {
        if (part.length == 0) {
            continue;
        }
        RawArray in(in_files[part.file], path);
        if (in.elem != 1 || in.size != (part.length + 1) / 2) {
            throw hal_exception(path + " in " + in_paths[part.file] + " is not the size of its genome");
        }
        ArrayReader reader(in, ws);
        hal_size_t bases_left = part.length;
        for (size_t n = reader.next(buf); n > 0; n = reader.next(buf)) {
            hal_size_t bases = min((hal_size_t)2 * n, bases_left);
            dna.append(buf, bases, genome.name + " in " + in_paths[part.file]);
            bases_left -= bases;
        }
        in.close();
    }
    dna.finish();
    writer.finish();
    out.close();
}

// the members of a top segment record, as hdf5TopSegment.cpp lays them out
struct TopLayout {
    size_t genome, bottom, paralogy, parent, reversed;
    TopLayout(const RawArray& a) :
        genome(a.member_offset("genomeIdx")), bottom(a.member_offset("bottomIdx")),
        paralogy(a.member_offset("paralogyIdx")), parent(a.member_offset("parentIdx")),
        reversed(a.member_offset("reverseFlag")) {
    }
    bool operator==(const TopLayout& o) const {
        return genome == o.genome && bottom == o.bottom && paralogy == o.paralogy && parent == o.parent &&
            reversed == o.reversed;
    }
};

// a child's genome's top segments: the records of each input, moved along by its offsets
static void copy_top(const MergePlan& plan, size_t g, hid_t out_file, const vector<hid_t>& in_files,
                     const vector<string>& in_paths, Workspace& ws) {
    const GenomePlan& genome = plan.genomes[g];
    string path = "/" + genome.name + "/TOP_ARRAY";
    RawArray out(out_file, path);
    if (out.size != genome.num_top + 1) {
        throw hal_exception(path + " does not hold " + to_string(genome.num_top) + " segments");
    }
    TopLayout layout(out);
    size_t elem = out.elem;
    ArrayWriter writer(out, ws);
    const char* buf = NULL;
    int64_t end = 0;
    for (const GenomePart& part : genome.parts) {
        if (part.num_top == 0) {
            continue;
        }
        RawArray in(in_files[part.file], path);
        if (in.size != part.num_top + 1 || in.elem != elem || !(TopLayout(in) == layout)) {
            throw hal_exception(path + " in " + in_paths[part.file] + " is not laid out as expected");
        }
        const int64_t dna_offset = part.dna_offset;
        const int64_t paralogy_offset = part.top_offset;
        const int64_t parent_offset = plan.genomes[0].part(part.file).bottom_offset;
        ArrayReader reader(in, ws);
        hal_size_t done = 0;
        for (size_t n = reader.next(buf); n > 0; n = reader.next(buf)) {
            // the input's last record is its end sentinel: it holds where its last segment ends
            size_t records = min((hal_size_t)n, part.num_top - done);
            char* dest = writer.append(records);
            ws.pool.run(records, 1 << 12, [&](size_t begin, size_t end_record) {
                    memset(dest + begin * elem, 0, (end_record - begin) * elem);
                    for (size_t r = begin; r < end_record; ++r) {
                        const char* src = buf + r * elem;
                        char* dst = dest + r * elem;
                        put_i64(dst + layout.genome, get_i64(src + layout.genome) + dna_offset);
                        put_i64(dst + layout.bottom, NULL_INDEX);
                        int64_t paralogy = get_i64(src + layout.paralogy);
                        put_i64(dst + layout.paralogy, paralogy != NULL_INDEX ? paralogy + paralogy_offset : NULL_INDEX);
                        int64_t parent = get_i64(src + layout.parent);
                        if (parent != NULL_INDEX) {
                            put_i64(dst + layout.parent, parent + parent_offset);
                            dst[layout.reversed] = src[layout.reversed];
                        } else {
                            put_i64(dst + layout.parent, NULL_INDEX);
                        }
                    }
                });
            if (records < n) {
                end = get_i64(buf + records * elem + layout.genome) + dna_offset;
            }
            done += n;
        }
        in.close();
    }
    // the merged end sentinel: only its coordinate is ever set
    char* sentinel = writer.append(1);
    memset(sentinel, 0, elem);
    put_i64(sentinel + layout.genome, end);
    writer.finish();
    out.close();
}

// the members of a bottom segment record, as hdf5BottomSegment.cpp lays them out
struct BottomLayout {
    size_t genome, length, top, children;
    static const size_t child_size = sizeof(hal_index_t) + sizeof(bool);
    BottomLayout(const RawArray& a) :
        genome(a.member_offset("genomeIdx")), length(a.member_offset("length")), top(a.member_offset("topIdx")),
        children(a.member_offset("childIndexes")) {
    }
    bool same_header(const BottomLayout& o) const {
        return genome == o.genome && length == o.length && top == o.top && children == o.children;
    }
};

// the root's bottom segments: the records of each input, moved along by its offsets, with each child's
// column moved to where the merged root has that child
static void copy_bottom(const MergePlan& plan, hid_t out_file, const vector<hid_t>& in_files,
                        const vector<string>& in_paths, Workspace& ws) {
    const GenomePlan& root = plan.genomes[0];
    string path = "/" + root.name + "/BOTTOM_ARRAY";
    RawArray out(out_file, path);
    size_t out_degree = plan.genomes.size() - 1;
    BottomLayout layout(out);
    if (out.size != root.num_bottom + 1 || out.elem != layout.children + out_degree * BottomLayout::child_size) {
        throw hal_exception(path + " is not laid out as expected");
    }
    size_t out_elem = out.elem;
    const size_t piece = max((size_t)1, BATCH_BYTES / out_elem);
    ArrayWriter writer(out, ws);
    const char* buf = NULL;
    int64_t end = 0;
    for (const GenomePart& part : root.parts) {
        if (part.num_bottom == 0) {
            continue;
        }
        const vector<size_t>& child_map = plan.child_map[part.file];
        size_t in_degree = child_map.size();
        RawArray in(in_files[part.file], path);
        size_t in_elem = in.elem;
        if (in.size != part.num_bottom + 1 || !BottomLayout(in).same_header(layout) ||
            in_elem != layout.children + in_degree * BottomLayout::child_size) {
            throw hal_exception(path + " in " + in_paths[part.file] + " is not laid out as expected");
        }
        const int64_t dna_offset = part.dna_offset;
        // the children of this input that are merged, and where their top segments start in the merged children
        vector<size_t> kept;
        vector<int64_t> top_offset(in_degree, 0);
        for (size_t c = 0; c < in_degree; ++c) {
            if (child_map[c] != NO_CHILD) {
                kept.push_back(c);
                top_offset[c] = plan.genomes[1 + child_map[c]].part(part.file).top_offset;
            }
        }
        ArrayReader reader(in, ws);
        hal_size_t done = 0;
        for (size_t n = reader.next(buf); n > 0; n = reader.next(buf)) {
            size_t records = min((hal_size_t)n, part.num_bottom - done);
            // a merged record can be much wider than an input's, when the merged root has many more children,
            // so they're staged a batch's worth of merged records at a time
            for (size_t first = 0; first < records; first += piece) {
                size_t count = min(piece, records - first);
                const char* from = buf + first * in_elem;
                char* dest = writer.append(count);
                ws.pool.run(count, 1 << 6, [&](size_t begin, size_t end_record) {
                        memset(dest + begin * out_elem, 0, (end_record - begin) * out_elem);
                        for (size_t r = begin; r < end_record; ++r) {
                            const char* src = from + r * in_elem;
                            char* dst = dest + r * out_elem;
                            put_i64(dst + layout.genome, get_i64(src + layout.genome) + dna_offset);
                            // the length is never set: it's the next segment's start that says where one ends
                            put_i64(dst + layout.top, NULL_INDEX);
                            char* dst_children = dst + layout.children;
                            for (size_t c = 0; c < out_degree; ++c) {
                                put_i64(dst_children + c * BottomLayout::child_size, NULL_INDEX);
                            }
                            const char* src_children = src + layout.children;
                            for (size_t c : kept) {
                                const char* s = src_children + c * BottomLayout::child_size;
                                int64_t child = get_i64(s);
                                if (child != NULL_INDEX) {
                                    char* d = dst_children + child_map[c] * BottomLayout::child_size;
                                    put_i64(d, child + top_offset[c]);
                                    d[sizeof(hal_index_t)] = s[sizeof(hal_index_t)];
                                }
                            }
                        }
                    });
            }
            if (records < n) {
                end = get_i64(buf + records * in_elem + layout.genome) + dna_offset;
            }
            done += n;
        }
        in.close();
    }
    char* sentinel = writer.append(1);
    memset(sentinel, 0, out_elem);
    put_i64(sentinel + layout.genome, end);
    writer.finish();
    out.close();
}

// is a member of an array's records an integer in this machine's byte order?
static bool native_order(const RawArray& a, const char* name) {
    int i = H5Tget_member_index(a.type, name);
    if (i < 0) {
        return false;
    }
    hid_t member = H5Tget_member_type(a.type, (unsigned)i);
    bool native = member >= 0 && H5Tget_class(member) == H5T_INTEGER &&
        H5Tget_order(member) == H5Tget_order(H5T_NATIVE_INT64);
    if (member >= 0) {
        H5Tclose(member);
    }
    return native;
}

// Can the inputs' arrays be copied here?  Not if HDF5 can't open an input itself (a URL, say), if an input's
// segments are laid out other than as this HAL lays them out, or if they're in the other byte order: those
// merge_hals() copies through the API instead.
static bool inputs_fit(const MergePlan& plan, const vector<string>& in_paths) {
    // HDF5 would print the errors that say they don't
    H5E_auto2_t error_func;
    void* error_data;
    H5Eget_auto2(H5E_DEFAULT, &error_func, &error_data);
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
    hid_t fapl = hdf5DefaultFileAccPropList().getId();
    bool fits = true;
    for (size_t f = 0; f < in_paths.size() && fits; ++f) {
        hid_t file = H5Fopen(in_paths[f].c_str(), H5F_ACC_RDONLY, fapl);
        if (file < 0) {
            fits = false;
            break;
        }
        try {
            for (size_t g = 0; g < plan.genomes.size() && fits; ++g) {
                const GenomePlan& genome = plan.genomes[g];
                const GenomePart* part = genome.find(f);
                if (part == NULL) {
                    continue;
                }
                if (part->length > 0) {
                    RawArray dna(file, "/" + genome.name + "/DNA_ARRAY");
                    fits = dna.elem == 1;
                }
                if (fits && g > 0 && part->num_top > 0) {
                    RawArray top(file, "/" + genome.name + "/TOP_ARRAY");
                    TopLayout layout(top);
                    fits = native_order(top, "genomeIdx") && native_order(top, "parentIdx");
                }
                if (fits && g == 0 && part->num_bottom > 0) {
                    RawArray bottom(file, "/" + genome.name + "/BOTTOM_ARRAY");
                    BottomLayout layout(bottom);
                    fits = bottom.elem == layout.children + plan.child_map[f].size() * BottomLayout::child_size &&
                        native_order(bottom, "genomeIdx");
                }
            }
        } catch (exception&) {
            // a member that isn't there
            fits = false;
        }
        H5Fclose(file);
    }
    H5Eset_auto2(H5E_DEFAULT, error_func, error_data);
    return fits;
}

// fill the merged genomes' DNA, top and bottom arrays, the API having made everything else
static void fill_arrays(const MergePlan& plan, const string& out_path, const vector<string>& in_paths,
                        size_t threads, bool progress) {
    // the file access properties HAL opens with, which among other things register its lz4 and zstd filters
    hid_t fapl = hdf5DefaultFileAccPropList().getId();
    hid_t out_file = H5Fopen(out_path.c_str(), H5F_ACC_RDWR, fapl);
    if (out_file < 0) {
        throw hal_exception("unable to open " + out_path);
    }
    Workspace ws(threads);
    vector<hid_t> in_files;
    for (const string& in_path : in_paths) {
        in_files.push_back(H5Fopen(in_path.c_str(), H5F_ACC_RDONLY, fapl));
        if (in_files.back() < 0) {
            throw hal_exception("unable to open " + in_path);
        }
    }
    for (size_t g = 0; g < plan.genomes.size(); ++g) {
        const GenomePlan& genome = plan.genomes[g];
        if (progress) {
            cerr << "[halMergeChroms]: copying " << genome.name << " from " << genome.parts.size() << " inputs" << endl;
        }
        if (genome.length > 0) {
            copy_dna(genome, out_file, in_files, in_paths, ws);
        }
        // the root has only bottom segments and its children only top segments, the merge being of star trees
        if (g == 0 && genome.num_bottom > 0) {
            copy_bottom(plan, out_file, in_files, in_paths, ws);
        }
        if (g > 0 && genome.num_top > 0) {
            copy_top(plan, g, out_file, in_files, in_paths, ws);
        }
    }
    for (hid_t in_file : in_files) {
        H5Fclose(in_file);
    }
    if (H5Fclose(out_file) < 0) {
        throw hal_exception("error closing " + out_path);
    }
}

// can the fast path read and write these?
static bool all_hdf5(CLParser* optionsParser, const vector<string>& in_paths) {
    if (optionsParser->getOption<string>("format") != STORAGE_FORMAT_HDF5) {
        return false;
    }
    for (const string& in_path : in_paths) {
        if (detectHalAlignmentFormat(in_path, optionsParser) != STORAGE_FORMAT_HDF5) {
            return false;
        }
    }
    return true;
}

int main(int argc, char** argv) {
    CLParser optionsParser(WRITE_ACCESS);
    initParser(&optionsParser);
    string in_hal_paths;
    string out_hal_path;
    bool progress;
    size_t threads;
    string ignore_genomes;
    try {
        optionsParser.parseOptions(argc, argv);
        in_hal_paths = optionsParser.getArgument<string>("inFiles");
        out_hal_path = optionsParser.getArgument<string>("outFile");
        progress = optionsParser.getFlag("progress");
        threads = max((size_t)1, optionsParser.getOption<size_t>("threads"));
        ignore_genomes = optionsParser.getOption<string>("ignoreGenomes");
    }
    catch(exception& e) {
        cerr << e.what() << endl;
        optionsParser.printUsage(cerr);
        exit(1);
    }

    vector<string> in_paths = chopString(in_hal_paths, ",");
    unordered_set<string> ignore;
    if (ignore_genomes != "\"\"") {
        for (const string& name : chopString(ignore_genomes, ",")) {
            ignore.insert(name);
        }
    }
    bool created = false;
    try {
        // map genome -> dimensions for each input alignment
        if (progress) {
            cerr << "[halMergeChroms]: Scanning dimensions of " << in_paths.size() << " input files." << endl;
        }
        pair<string, unordered_map<string, vector<Sequence::Info>>> rd = get_hal_dimensions(&optionsParser, in_paths, ignore);
        string& root_name = rd.first;
        unordered_map<string, vector<Sequence::Info>>& dimensions = rd.second;

        // create the new file
        if (progress) {
            cerr << "[halMergeChroms]: Creating empty alignment: " << out_hal_path << endl;
        }
        AlignmentPtr alignment(openHalAlignment(out_hal_path, &optionsParser, READ_ACCESS | WRITE_ACCESS | CREATE_ACCESS));
        created = true;

        // set up the size of each genome, staring with the root
        Genome* root_genome = alignment->addRootGenome(root_name);
        for (auto& kv : dimensions) {
            if (kv.first != root_name) {
                Genome* leaf_genome = alignment->addLeafGenome(kv.first, root_name, 1);
                leaf_genome->setDimensions(kv.second);
            }
        }
        // important to set root dimensions after adding leaves so bottom segments have right number of slots
        root_genome->setDimensions(dimensions.at(root_name));

        bool filled = false;
        if (all_hdf5(&optionsParser, in_paths)) {
            MergePlan plan = make_plan(&optionsParser, alignment, in_paths, ignore);
            if (inputs_fit(plan, in_paths)) {
                // the API has laid the merged genomes out: close it, then fill their arrays straight through HDF5
                alignment->close();
                fill_arrays(plan, out_hal_path, in_paths, threads, progress);
                filled = true;
            } else if (progress) {
                cerr << "[halMergeChroms]: The inputs can't be copied directly, so they'll be copied through the API" << endl;
            }
        }
        if (!filled) {
            // copy over over everything
            merge_hals(&optionsParser, alignment, in_paths, ignore, progress);
            if (progress) {
                cerr << "[halMergeChroms]: Writing merged alignment" << endl;
            }
        }
    } catch (exception& e) {
        cerr << "[halMergeChroms]: Error: " << e.what() << endl;
        if (created) {
            // a merged file that's only partly filled can look whole
            remove(out_hal_path.c_str());
        }
        return 1;
    }

    return 0;
}

