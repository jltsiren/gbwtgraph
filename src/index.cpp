#include <gbwtgraph/index.h>
#include <gbwtgraph/internal.h>
#include <gbwt/fast_locate.h>
#include <iostream>
#include <memory>
#include <mutex>

#include <omp.h>

namespace gbwtgraph
{

//------------------------------------------------------------------------------

const std::string PATH_NAME_FIELDS_TAG = "path_name_fields";
// We need this because PathIdMap is not meant to be part of the library
// interface.
const size_t MAX_PATH_IDS = PathIdMap::MAX_HAPLOTYPES;

//------------------------------------------------------------------------------

template<typename KeyType>
void index_haplotypes
(
  const GBZ& gbz, MinimizerIndex<KeyType>& index,
  const std::function<const KmerEncoding::code_type*(const pos_t&)>& get_payload
)
{
  using minimizer_type = typename MinimizerIndex<KeyType>::minimizer_type;
  using code_type = KmerEncoding::code_type;
  using value_type = KmerEncoding::value_type;

  struct alignas(CACHE_LINE_SIZE) Cache
  {
    std::vector<std::pair<minimizer_type, pos_t>> data;
  };

  // Take the graph reference for convenience.
  // Also copy graph name and relationships from GBZ tags to MinimizerIndex tags.
  const GBWTGraph& graph = gbz.graph;
  GraphName graph_name = gbz.graph_name();
  index.set_graph_name(graph_name);

  // Minimizer caching. We only generate the payloads after we have removed duplicate positions.
  int threads = omp_get_max_threads();
  constexpr size_t MINIMIZER_CACHE_SIZE = 1024;
  std::vector<Cache> cache(threads);
  auto flush_cache = [&](int thread_id)
  {
    auto& current_cache = cache[thread_id].data;
    gbwt::removeDuplicates(current_cache, false);
    std::vector<code_type> payloads;
    size_t payload_size = index.payload_size();
    payloads.reserve(current_cache.size() * payload_size);
    for (auto& minimizer : current_cache)
    {
      const code_type* payload = get_payload(minimizer.second);
      for(size_t i = 0; i < payload_size; i++) { payloads.push_back(payload[i]); }
    }
    #pragma omp critical (minimizer_index)
    {
      for(size_t i = 0, payload_offset = 0; i < current_cache.size(); i++, payload_offset += payload_size)
      {
        value_type value(Position(current_cache[i].second), &payloads[payload_offset]);
        index.insert(current_cache[i].first, value);
      }
    }
    current_cache.clear();
  };

  // Minimizer finding.
  auto find_minimizers = [&](const std::vector<handle_t>& traversal, const std::string& seq)
  {
    std::vector<minimizer_type> minimizers = index.minimizers(seq); // Calls syncmers() when appropriate.
    auto iter = traversal.begin();
    size_t node_start = 0;
    int thread_id = omp_get_thread_num();
    for(minimizer_type& minimizer : minimizers)
    {
      if(minimizer.empty()) { continue; }

      // Find the node covering minimizer starting position.
      size_t node_length = graph.get_length(*iter);
      while(node_start + node_length <= minimizer.offset)
      {
        node_start += node_length;
        ++iter;
        node_length = graph.get_length(*iter);
      }
      pos_t pos { graph.get_id(*iter), graph.get_is_reverse(*iter), minimizer.offset - node_start };
      if(minimizer.is_reverse) { pos = reverse_base_pos(pos, node_length); }
      if(!Position::valid_offset(pos))
      {
        #pragma omp critical (cerr)
        {
          std::cerr << "index_haplotypes(): Node offset " << offset(pos) << " is too large" << std::endl;
        }
        std::exit(EXIT_FAILURE);
      }
      cache[thread_id].data.emplace_back(minimizer, pos);
    }
    if(cache[thread_id].data.size() >= MINIMIZER_CACHE_SIZE) { flush_cache(thread_id); }
  };

  // Traverse all haplotype windows
  for_each_haplotype_window(graph, index.window_bp(), find_minimizers, (threads > 1));
  for(int thread_id = 0; thread_id < threads; thread_id++) { flush_cache(thread_id); }
}

// Instantiate the template, as we did not define the function in the header.

template void index_haplotypes<Key64>
(
  const GBZ& gbz, MinimizerIndex<Key64>& index,
  const std::function<const KmerEncoding::code_type*(const pos_t&)>& get_payload
);

template void index_haplotypes<Key128>
(
  const GBZ& gbz, MinimizerIndex<Key128>& index,
  const std::function<const KmerEncoding::code_type*(const pos_t&)>& get_payload
);

//------------------------------------------------------------------------------

template<typename KeyType>
void index_haplotypes_with_paths
(
  const GBZ& gbz, MinimizerIndex<KeyType>& index,
  const std::function<const KmerEncoding::code_type*(const pos_t&)>& get_payload
)
{
  if(index.payload_size() == 0)
  {
    std::string msg = "index_haplotypes_with_paths(): Payload size must be greater than zero";
    throw std::runtime_error(msg);
  }

  using minimizer_type = typename MinimizerIndex<KeyType>::minimizer_type;
  using code_type = KmerEncoding::code_type;
  using value_type = KmerEncoding::value_type;

  // This version needs the path corresponding to the minimizer.
  struct alignas(CACHE_LINE_SIZE) Cache
  {
      std::vector<std::tuple<minimizer_type, pos_t, std::vector<gbwt::node_type>>> data;
  };

  // Take the graph reference for convenience.
  // Also copy graph name and relationships from GBZ tags to MinimizerIndex tags.
  const GBWTGraph& graph = gbz.graph;
  GraphName graph_name = gbz.graph_name();
  index.set_graph_name(graph_name);

  int threads = omp_get_max_threads();
  constexpr size_t MINIMIZER_CACHE_SIZE = 1024;
  std::vector<Cache> cache(threads);
  const gbwt::Metadata& metadata = graph.index->metadata;
  PathIdMap path_ids_map(metadata);
  index.set_tag(PATH_NAME_FIELDS_TAG, PathIdMap::key_type_str(path_ids_map.key_type()));

  // Build the r-index once. Locate queries against the per-thread state_cache
  // miss frequently (the cache is local to each flush_cache invocation), so the
  // O(occ) FastLocate amortises far below the cost of CachedGBWT::locate's
  // walk-back through the BWT.
  
  // start timer 
  auto start_time = std::chrono::high_resolution_clock::now();
  std::cerr << "Building r-index for locate queries..." << std::endl;
  gbwt::FastLocate r_index(*graph.index);
  auto end_time = std::chrono::high_resolution_clock::now();
  auto duration = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time).count();
  std::cerr << "Done building r-index in " << duration << " seconds" << std::endl;
  // Minimizer caching. We only generate the payloads after we have removed duplicate positions.
  auto flush_cache = [&](int thread_id)
  {
    // Haplotypes for search states we have already seen.
    std::unordered_map<gbwt::SearchState, code_type, SearchStateHasher> state_cache;
    auto cached_gbwt = graph.get_cache();
    auto& current_cache = cache[thread_id].data;
    gbwt::removeDuplicates(current_cache, false);

    // Determine the payloads.
    std::vector<code_type> payloads;
    size_t payload_size = index.payload_size();
    payloads.reserve(current_cache.size() * payload_size);
    for(auto& minimizer : current_cache)
    {
      // Fill in the payload except for the last word.
      const code_type* payload = get_payload(std::get<1>(minimizer));
      for(size_t i = 0; i < payload_size - 1; i++) { payloads.push_back(payload[i]); }

      // Determine the haplotypes that contain the minimizer.
      auto& traversed_nodes = std::get<2>(minimizer);
      gbwt::SearchState state = cached_gbwt.find(traversed_nodes.begin(), traversed_nodes.end());
      auto iter = state_cache.find(state);
      if(iter != state_cache.end())
      {
        payloads.push_back(iter->second);
      }
      else
      {
        code_type haps = 0;
        for(gbwt::size_type seq_id : r_index.locate(state))
        {
          const gbwt::PathName& path = metadata.path(gbwt::Path::id(seq_id));
          auto id = path_ids_map.id(path);
          haps |= (code_type(1) << id);
        }
        payloads.push_back(haps);
        state_cache[state] = haps;
      }
    }

    // And now flush the cache. We use insert_with_last_payload_word_or so that
    // collisions on (key, Position) coming from different kmer-paths (typically
    // at node boundaries with alternative successors sharing their first k-1 bp)
    // OR-merge the haplotype bitmap stored in the last payload word, instead of
    // silently dropping the second inserter's bits.
    #pragma omp critical (minimizer_index)
    {
      for(size_t i = 0, payload_offset = 0; i < current_cache.size(); i++, payload_offset += payload_size)
      {
        value_type value(Position(std::get<1>(current_cache[i])), &payloads[payload_offset]);
        index.insert_with_last_payload_word_or(std::get<0>(current_cache[i]), value);
      }
    }
    current_cache.clear();
  };

  // Minimizer finding logic.
  auto find_minimizers = [&](const std::vector<handle_t>& traversal, const std::string& seq)
  {
    std::vector<minimizer_type> minimizers = index.minimizers(seq); // Calls syncmers() when appropriate.
    auto iter = traversal.begin();
    size_t path_offset = 0;
    size_t node_start = 0;
    int thread_id = omp_get_thread_num();

    for(minimizer_type& minimizer : minimizers)
    {
      if (minimizer.empty()) { continue; }

      // Find the node covering minimizer starting position and the path corresponding to the minimizer.
      size_t node_length = graph.get_length(*iter);
      while(node_start + node_length <= minimizer.offset)
      {
        node_start += node_length;
        ++iter; path_offset++;
        node_length = graph.get_length(*iter);
      }
      pos_t pos { graph.get_id(*iter), graph.get_is_reverse(*iter), minimizer.offset - node_start };
      std::vector<gbwt::node_type> traversed_nodes = extract_kmer_path(graph, traversal, path_offset, offset(pos), index.k(), minimizer.is_reverse);
      if(minimizer.is_reverse) { pos = reverse_base_pos(pos, node_length); }
      if(!Position::valid_offset(pos))
      {
        #pragma omp critical (cerr)
        {
          std::cerr << "index_haplotypes(): Node offset " << offset(pos) << " is too large" << std::endl;
        }
        std::exit(EXIT_FAILURE);
      }

      cache[thread_id].data.emplace_back(minimizer, pos, traversed_nodes);
    }

    if(cache[thread_id].data.size() >= MINIMIZER_CACHE_SIZE) { flush_cache(thread_id); }
  };

  // Traverse all haplotype windows
  for_each_haplotype_window(graph, index.window_bp(), find_minimizers, (threads > 1));
  for(int thread_id = 0; thread_id < threads; thread_id++) { flush_cache(thread_id); }
}

// Instantiate the template, as we did not define the function in the header.

template void index_haplotypes_with_paths<Key64>
(
  const GBZ& gbz, MinimizerIndex<Key64>& index,
  const std::function<const KmerEncoding::code_type*(const pos_t&)>& get_payload
);

template void index_haplotypes_with_paths<Key128>
(
  const GBZ& gbz, MinimizerIndex<Key128>& index,
  const std::function<const KmerEncoding::code_type*(const pos_t&)>& get_payload
);

//------------------------------------------------------------------------------

template<class KeyType>
std::vector<Kmer<KeyType>>
canonical_kmers(std::string::const_iterator begin, std::string::const_iterator end, size_t k)
{
  std::vector<Kmer<KeyType>> result;
  if(k == 0 || k > KeyType::KMER_MAX_LENGTH)
  {
    std::cerr << "canonical_kmers(): k must be between 1 and " << KeyType::KMER_MAX_LENGTH << std::endl;
    return result;
  }

  size_t valid_chars = 0, offset = 0;
  KeyType forward_key, reverse_key;
  std::string::const_iterator iter = begin;
  while(iter != end)
  {
    forward_key.forward(k, *iter, valid_chars);
    reverse_key.reverse(k, *iter);
    if(valid_chars >= k)
    {
      if(forward_key < reverse_key)
      {
        result.push_back({ forward_key, forward_key.hash(), offset_type(offset - (k - 1)), false });
      }
      else
      {
        result.push_back({ reverse_key, reverse_key.hash(), offset_type(offset), true });
      }
    }
    ++iter; offset++;
  }

  std::sort(result.begin(), result.end());
  return result;
}

// Instantiate the template, as we did not define the function in the header.

template std::vector<Kmer<Key64>>
canonical_kmers<Key64>(std::string::const_iterator begin, std::string::const_iterator end, size_t k);

template std::vector<Kmer<Key128>>
canonical_kmers<Key128>(std::string::const_iterator begin, std::string::const_iterator end, size_t k);

//------------------------------------------------------------------------------

template<class KeyType>
void build_kmer_index(const GBWTGraph& graph, KmerIndex<KeyType>& index, size_t k, const std::function<bool(KeyType)>& include)
{
  using kmer_type = Kmer<KeyType>;
  using code_type = KmerEncoding::code_type;
  using value_type = KmerEncoding::value_type;
  struct alignas(CACHE_LINE_SIZE) Cache
  {
    std::vector<std::pair<kmer_type, Position>> data;
  };

  // Kmer caching.
  int threads = omp_get_max_threads();
  std::vector<Cache> cache(threads);
  constexpr size_t KMER_CACHE_SIZE = 1024;
  std::vector<code_type> null_payload(index.payload_size(), 0);
  auto flush_cache = [&](int thread_id)
  {
    auto& current_cache = cache[thread_id].data;
    gbwt::removeDuplicates(current_cache, false);
    #pragma omp critical (kmer_index)
    {
      for(auto& kmer : current_cache)
      {
        value_type value(Position(kmer.second), null_payload.data());
        index.insert(kmer.first.key, value, kmer.first.hash);
      }
    }
    current_cache.clear();
  };

  // Kmer finding.
  auto find_kmers = [&](const std::vector<handle_t>& traversal, const std::string& seq)
  {
    std::vector<kmer_type> kmers = canonical_kmers<KeyType>(seq, k);
    auto iter = traversal.begin();
    size_t node_start = 0;
    int thread_id = omp_get_thread_num();
    for(auto kmer : kmers)
    {
      if(kmer.empty()) { continue; }

      // Find the node covering kmer starting position.
      size_t node_length = graph.get_length(*iter);
      while(node_start + node_length <= kmer.offset)
      {
        node_start += node_length;
        ++iter;
        node_length = graph.get_length(*iter);
      }
      pos_t pos { graph.get_id(*iter), graph.get_is_reverse(*iter), kmer.offset - node_start };
      if(kmer.is_reverse) { pos = reverse_base_pos(pos, node_length); }
      if(include(kmer.key)) { cache[thread_id].data.emplace_back(kmer, Position(pos)); }
    }
    if(cache[thread_id].data.size() >= KMER_CACHE_SIZE) { flush_cache(thread_id); }
  };

  // Count all kmers.
  for_each_haplotype_window(graph, k, find_kmers, (threads > 1));
  for(int thread_id = 0; thread_id < threads; thread_id++) { flush_cache(thread_id); }
}

// Instantiate the template, as we did not define the function in the header.

template void
build_kmer_index<Key64>(const GBWTGraph& graph, KmerIndex<Key64>& index, size_t k, const std::function<bool(Key64)>& include);

template void
build_kmer_index<Key128>(const GBWTGraph& graph, KmerIndex<Key128>& index, size_t k, const std::function<bool(Key128)>& include);

//------------------------------------------------------------------------------

template<class KeyType>
void build_kmer_indexes(const GBWTGraph& graph, std::array<KmerIndex<KeyType>, 4>& indexes, size_t k)
{
  size_t payload_size = indexes[0].payload_size();
  for(size_t i = 1; i < indexes.size(); i++)
  {
    if(indexes[i].payload_size() != payload_size)
    {
      throw std::runtime_error("build_kmer_indexes(): All indexes must have the same payload size");
    }
  }

  using kmer_type = Kmer<KeyType>;
  using code_type = KmerEncoding::code_type;
  using value_type = KmerEncoding::value_type;
  struct alignas(CACHE_LINE_SIZE) Cache
  {
    std::array<std::vector<std::pair<kmer_type, Position>>, 4> data;
  };

  // Kmer caching.
  int threads = omp_get_max_threads();
  std::array<std::mutex, 4> mutexes;
  std::vector<Cache> cache(threads);
  constexpr size_t KMER_CACHE_SIZE = 1024;
  std::vector<code_type> null_payload(payload_size, 0);
  auto flush_cache = [&](int thread_id, size_t index)
  {
    auto& current_cache = cache[thread_id].data[index];
    gbwt::removeDuplicates(current_cache, false);
    {
      std::lock_guard<std::mutex> lock(mutexes[index]);
      for(auto& kmer : current_cache)
      {
        value_type value(Position(kmer.second), null_payload.data());
        indexes[index].insert(kmer.first.key, value, kmer.first.hash);
      }
    }
    current_cache.clear();
  };

  // Kmer finding.
  auto find_kmers = [&](const std::vector<handle_t>& traversal, const std::string& seq)
  {
    std::vector<kmer_type> kmers = canonical_kmers<KeyType>(seq, k);
    auto iter = traversal.begin();
    size_t node_start = 0;
    int thread_id = omp_get_thread_num();
    for(auto kmer : kmers)
    {
      if(kmer.empty()) { continue; }

      // Find the node covering kmer starting position.
      size_t node_length = graph.get_length(*iter);
      while(node_start + node_length <= kmer.offset)
      {
        node_start += node_length;
        ++iter;
        node_length = graph.get_length(*iter);
      }
      pos_t pos { graph.get_id(*iter), graph.get_is_reverse(*iter), kmer.offset - node_start };
      if(kmer.is_reverse) { pos = reverse_base_pos(pos, node_length); }

      // Insert the kmer into the right index.
      size_t index = kmer.key.access_raw(k, k / 2);
      if(index < indexes.size()) { cache[thread_id].data[index].emplace_back(kmer, Position(pos)); }
    }
    for(size_t i = 0; i < indexes.size(); i++)
    {
      if(cache[thread_id].data[i].size() >= KMER_CACHE_SIZE) { flush_cache(thread_id, i); }
    }
  };

  // Count all kmers.
  for_each_haplotype_window(graph, k, find_kmers, (threads > 1));
  for(int thread_id = 0; thread_id < threads; thread_id++)
  {
    for(size_t index = 0; index < indexes.size(); index++) { flush_cache(thread_id, index); }
  }
}

// Instantiate the template, as we did not define the function in the header.

template void
build_kmer_indexes<Key64>(const GBWTGraph& graph, std::array<KmerIndex<Key64>, 4>& indexes, size_t k);

template void
build_kmer_indexes<Key128>(const GBWTGraph& graph, std::array<KmerIndex<Key128>, 4>& indexes, size_t k);

//------------------------------------------------------------------------------

namespace
{

// A hit for a kmer in the graph. The hits are sorted by the hash of the kmer.
template<class KeyType>
struct KmerHit
{
  size_t   hash;
  KeyType  key;
  Position pos;

  bool operator<(const KmerHit& another) const
  {
    if(this->hash != another.hash) { return (this->hash < another.hash); }
    if(this->key != another.key) { return (this->key < another.key); }
    return (this->pos < another.pos);
  }

  bool operator==(const KmerHit& another) const
  {
    return (this->key == another.key && this->pos == another.pos);
  }
};

/*
  A kmer index for finding frequent kmers using multiple threads.

  The hash table is divided into 2^n shards. Each shard is a KmerIndex with its
  own mutex. The n high-order bits of the hash determine the shard, while
  KmerIndex uses the low-order bits for finding the cell. A thread only locks
  one shard at a time. Because there are many more shards than threads, the
  threads rarely have to wait for each other.

  A kmer is frequent if it has more than threshold hits. Once a kmer is known
  to be frequent, any further hits are ignored in order to save time and space.
*/
template<class KeyType>
class ShardedKmerIndex
{
public:
  typedef KmerIndex<KeyType> index_type;
  typedef KmerHit<KeyType> hit_type;

  // The number of shards is this many times the number of threads, rounded up
  // to a power of 2.
  constexpr static size_t SHARDS_PER_THREAD = 16;

  // Each thread caches on the average this many hits per shard before inserting
  // them, which keeps the cost of locking the shards low.
  constexpr static size_t HITS_PER_SHARD = 16;

  // Creates an index with around the given number of cells over all shards, but
  // at least INITIAL_CAPACITY cells in each shard. The number of shards only
  // depends on the number of threads, because a hash table that is initially
  // small may still grow large.
  ShardedKmerIndex(size_t threads, size_t cell_count, size_t threshold) :
    threshold(threshold), shard_bits(0)
  {
    while((size_t(1) << this->shard_bits) < SHARDS_PER_THREAD * threads) { this->shard_bits++; }

    // The number of cells in a KmerIndex must be a power of 2.
    size_t shard_cells = index_type::INITIAL_CAPACITY;
    while(shard_cells < (cell_count >> this->shard_bits)) { shard_cells *= 2; }

    // Initializing a large hash table takes time, so we do it in parallel.
    this->shards.resize(size_t(1) << this->shard_bits);
    #pragma omp parallel for schedule(dynamic, 1)
    for(size_t i = 0; i < this->shards.size(); i++)
    {
      this->shards[i] = std::make_unique<Shard>(shard_cells);
    }
  }

  // Deleting a large hash table also takes time, so we do it in parallel.
  ~ShardedKmerIndex()
  {
    #pragma omp parallel for schedule(dynamic, 1)
    for(size_t i = 0; i < this->shards.size(); i++) { this->shards[i].reset(); }
  }

  ShardedKmerIndex(const ShardedKmerIndex&) = delete;
  ShardedKmerIndex& operator=(const ShardedKmerIndex&) = delete;

  // Number of hits a thread should cache before inserting them.
  size_t cache_size() const { return HITS_PER_SHARD * this->shards.size(); }

  // Inserts the cached hits into the index and clears the cache. Multiple
  // threads can call this at the same time, each with its own cache.
  void insert(std::vector<hit_type>& hits)
  {
    // After sorting, the hits for each shard are consecutive.
    gbwt::removeDuplicates(hits, false);
    auto iter = hits.begin();
    while(iter != hits.end())
    {
      size_t shard_id = this->shard_for(iter->hash);
      Shard& shard = *(this->shards[shard_id]);
      std::lock_guard<std::mutex> lock(shard.mutex);
      while(iter != hits.end() && this->shard_for(iter->hash) == shard_id)
      {
        if(shard.index.count(iter->key, iter->hash) <= this->threshold)
        {
          shard.index.insert(iter->key, KmerEncoding::value_type(iter->pos, nullptr), iter->hash);
        }
        ++iter;
      }
    }
    hits.clear();
  }

  // Appends the frequent kmers to the result in an arbitrary order. This must
  // not be called while other threads are still inserting hits.
  void select_frequent(std::vector<KeyType>& result) const
  {
    #pragma omp parallel for schedule(dynamic, 1)
    for(size_t i = 0; i < this->shards.size(); i++)
    {
      std::vector<KeyType> found;
      this->shards[i]->index.for_each_kmer([&](KeyType key, KmerEncoding::multi_value_type values)
      {
        if(values.second > this->threshold)
        {
          found.push_back(key);
          found.back().clear_pointer();
        }
      });
      #pragma omp critical (frequent_kmers)
      {
        result.insert(result.end(), found.begin(), found.end());
      }
    }
  }

private:
  struct alignas(CACHE_LINE_SIZE) Shard
  {
    std::mutex mutex;
    index_type index;

    explicit Shard(size_t cell_count) : index(cell_count, 0) {}
  };

  size_t threshold;
  size_t shard_bits;
  std::vector<std::unique_ptr<Shard>> shards;

  size_t shard_for(size_t hash) const { return hash >> (gbwt::WORD_BITS - this->shard_bits); }
};

// Does a single pass over the graph, only considering the kmers for which
// include(key) returns true. Appends the frequent kmers to the result in an
// arbitrary order.
template<class KeyType>
void append_frequent_kmers
(
  const GBWTGraph& graph, size_t k, size_t threshold, size_t hash_table_size,
  const std::function<bool(KeyType)>& include, std::vector<KeyType>& result
)
{
  struct alignas(CACHE_LINE_SIZE) Cache
  {
    std::vector<KmerHit<KeyType>> data;
  };

  // Hit caching.
  int threads = omp_get_max_threads();
  ShardedKmerIndex<KeyType> index(threads, hash_table_size, threshold);
  std::vector<Cache> cache(threads);

  // Kmer finding.
  auto find_kmers = [&](const std::vector<handle_t>& traversal, const std::string& seq)
  {
    std::vector<Kmer<KeyType>> kmers = canonical_kmers<KeyType>(seq, k);
    auto iter = traversal.begin();
    size_t node_start = 0;
    auto& current_cache = cache[omp_get_thread_num()].data;
    for(const Kmer<KeyType>& kmer : kmers)
    {
      if(kmer.empty() || !include(kmer.key)) { continue; }

      // Find the node covering kmer starting position.
      size_t node_length = graph.get_length(*iter);
      while(node_start + node_length <= kmer.offset)
      {
        node_start += node_length;
        ++iter;
        node_length = graph.get_length(*iter);
      }
      pos_t pos { graph.get_id(*iter), graph.get_is_reverse(*iter), kmer.offset - node_start };
      if(kmer.is_reverse) { pos = reverse_base_pos(pos, node_length); }
      current_cache.push_back({ kmer.hash, kmer.key, Position(pos) });
      if(current_cache.size() >= index.cache_size()) { index.insert(current_cache); }
    }
  };

  // Count all kmers. We always start a parallel region, even with a single
  // thread. If the caller is already in a parallel region, the thread number
  // would otherwise be from that region and possibly out of bounds.
  for_each_haplotype_window(graph, k, find_kmers, true);
  #pragma omp parallel for schedule(dynamic, 1)
  for(int thread_id = 0; thread_id < threads; thread_id++) { index.insert(cache[thread_id].data); }
  index.select_frequent(result);
}

} // anonymous namespace

template<class KeyType>
std::vector<KeyType>
frequent_kmers(const GBWTGraph& graph, size_t k, size_t threshold, bool space_efficient, size_t hash_table_size)
{
  std::vector<KeyType> result;
  if(space_efficient)
  {
    for(char base : { 'A', 'C', 'G', 'T' })
    {
      std::function<bool(KeyType)> include = [&](KeyType key) -> bool { return (key.access(k, k / 2) == base); };
      append_frequent_kmers(graph, k, threshold, hash_table_size, include, result);
    }
  }
  else
  {
    std::function<bool(KeyType)> include = [](KeyType) -> bool { return true; };
    append_frequent_kmers(graph, k, threshold, hash_table_size, include, result);
  }

  gbwt::parallelQuickSort(result.begin(), result.end());
  return result;
}

// Instantiate the template, as we did not define the function in the header.

template std::vector<Key64>
frequent_kmers<Key64>(const GBWTGraph& graph, size_t k, size_t threshold, bool space_efficient, size_t hash_table_size);

template std::vector<Key128>
frequent_kmers<Key128>(const GBWTGraph& graph, size_t k, size_t threshold, bool space_efficient, size_t hash_table_size);

//------------------------------------------------------------------------------

} // namespace gbwtgraph
