#ifndef GBWTGRAPH_INTERNAL_H
#define GBWTGRAPH_INTERNAL_H

#include <gbwtgraph/gbz.h>

#include <iostream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

/*
  internal.h: Internal support structures.
*/

namespace gbwtgraph
{

//------------------------------------------------------------------------------

/*
  A buffered TSV writer for single-threaded situations.
*/
struct TSVWriter
{
  explicit TSVWriter(std::ostream& out);
  ~TSVWriter();

  void put(char c)
  {
    this->buffer.push_back(c);
    if(this->buffer.size() >= BUFFER_SIZE) { this->flush(); }
  }
  void newline() { this->put('\n'); }
  void newfield() { this->put('\t'); }

  void write(std::string_view view);
  void write(size_t value)
  {
    std::string str = std::to_string(value);
    this->write(str);
  }

  void flush();

  // Buffer this many bytes;
  constexpr static size_t BUFFER_SIZE = 4 * 1048576;

  std::vector<char> buffer;
  std::ostream&     out;
};

//------------------------------------------------------------------------------

/*
  A buffered TSV writer where the buffer grows as necessary and must be flushed
  explicitly. Intended for multi-threaded situations.
*/
struct ManualTSVWriter
{
  explicit ManualTSVWriter(std::ostream& out);

  void put(char c) { this->buffer.push_back(c); }
  void newline() { this->put('\n'); }
  void newfield() { this->put('\t'); }

  void write(std::string_view view) { this->buffer.insert(this->buffer.end(), view.begin(), view.end()); }
  void write(size_t value)
  {
    std::string str = std::to_string(value);
    this->write(str);
  }

  bool full() const { return this->buffer.size() >= BUFFER_FULL; }
  void flush();

  // Buffer this many bytes;
  constexpr static size_t BUFFER_SIZE = 4 * 1048576;

  // The buffer is (almost) full at this size.
  constexpr static size_t BUFFER_FULL = BUFFER_SIZE - 4096;

  std::vector<char> buffer;
  std::ostream&     out;
};

//------------------------------------------------------------------------------

/*
  In the following, the writer can be either TSVWriter or ManualTSVWriter. We
  only deal with nodes and edges (rather than segments and links). We further
  assume that the graph is small enough that caching segment names is not
  necessary.
*/

// Write a GFA header to the given writer.
// Set `reference_samples = nullptr` if there are no reference samples.
template<class Writer>
void
write_gfa_header(Writer& writer, const std::string* reference_samples)
{
  writer.put('H'); writer.newfield();
  writer.write(std::string("VN:Z:1.1"));
  if(reference_samples != nullptr)
  {
    writer.newfield();
    writer.write(REFERENCE_SAMPLE_LIST_GFA_TAG);
    writer.put(':');
    writer.put('Z');
    writer.put(':');
    writer.write(*reference_samples);
  }
  writer.newline();
}

// Write a node as a GFA segment to the given writer.
template<class Writer>
void
write_gfa_segment(Writer& writer, nid_t node_id, std::string_view sequence)
{
  writer.put('S'); writer.newfield();
  writer.write(node_id); writer.newfield();
  writer.write(sequence); writer.newline();
}

// Write an edge as a GFA link to the given writer.
template<class Writer>
void
write_gfa_link(Writer& writer, gbwt::node_type from, gbwt::node_type to)
{
  writer.put('L'); writer.newfield();
  writer.write(gbwt::Node::id(from)); writer.newfield();
  writer.put(gbwt::Node::is_reverse(from) ? '-' : '+'); writer.newfield();
  writer.write(gbwt::Node::id(to)); writer.newfield();
  writer.put(gbwt::Node::is_reverse(to) ? '-' : '+'); writer.newfield();
  writer.write("0M"); writer.newline();
}

// Write a path as a GFA walk to the given writer.
// Set `weight = nullptr` and/or `cigar = nullptr` if the information is not available.
template<class Writer>
void
write_gfa_walk(
  Writer& writer,
  const gbwt::vector_type& path, const gbwt::FullPathName& path_name,
  size_t length, const size_t* weight, const std::string* cigar
)
{
  writer.put('W'); writer.newfield();
  writer.write(path_name.sample_name); writer.newfield();
  // NOTE: It was a mistake to define NO_PHASE as unsigned -1.
  // GFA uses 0, which is much more convenient.
  size_t haplotype = (path_name.haplotype == GBWTGraph::NO_PHASE ? 0 : path_name.haplotype);
  writer.write(haplotype); writer.newfield();
  writer.write(path_name.contig_name); writer.newfield();
  writer.write(path_name.offset); writer.newfield();
  writer.write(path_name.offset + length); writer.newfield();

  for(gbwt::node_type node : path)
  {
    writer.put((gbwt::Node::is_reverse(node) ? '<' : '>'));
    writer.write(gbwt::Node::id(node));
  }

  if(weight != nullptr)
  {
    writer.newfield();
    writer.write(std::string("WT:i:"));
    writer.write(*weight);
  }
  if(cigar != nullptr)
  {
    writer.newfield();
    writer.write(std::string("CG:Z:"));
    writer.write(*cigar);
  }

  writer.newline();
}

//------------------------------------------------------------------------------

struct GFAGrammarIterator;

/*
  A collection of grammar rules from GFA Q-lines.
  This class provides iterators over the expansions of any rule, both in
  forward and reverse complement orientations.

  TODO: Should we store the expansion length for each rule?
*/
class GFAGrammar
{
public:
  // The expansion of a rule is a list of (rule / segment name, is_reverse) pairs.
  using expansion_type = std::vector<std::pair<std::string, bool>>;

  // A rule is a mapping from a rule name to its expansion.
  using rule_type = std::unordered_map<std::string, expansion_type>::const_iterator;

  size_t size() const { return this->rules.size(); }
  bool empty() const { return this->rules.empty(); }

  // Inserts a new rule. Returns true if the insertion was successful
  // and false if the rule already existed.
  // No attempt is made to avoid cycles or empty expansions.
  bool insert(std::string&& rule_name, expansion_type&& expansion)
  {
    return this->rules.emplace(rule_name, expansion).second;
  }

  // Returns an iterator over the expansion of the given rule in the given direction.
  GFAGrammarIterator iter(const std::string& rule_name, bool is_reverse) const;

  // Returns an iterator to the expansion of the given rule, or `no_rule()` if the rule does not exist.
  rule_type expand(const std::string& rule_name) const { return this->rules.find(rule_name); }

  // Returns an iterator that indicates that the rule does not exist.
  rule_type no_rule() const { return this->rules.end(); }

  // Returns the first segment name in the expansion of the given symbol in forward orientation.
  // Returns the symbol itself if it is not a rule.
  // This can be used for assigning a rule to a graph component.
  std::string first_segment(const std::string& symbol) const;

  // Validates the grammar:
  // * there are no cycles;
  // * names do not clash with node/segment names (in the given graph);
  // * all names on the right side of productions exist as segments or rules; and
  // * all expansions are nontrivial (length >= 2).
  // Throws `std::runtime_error` if the grammar is invalid.
  void validate(const NaiveGraph& graph) const;

private:
  std::unordered_map<std::string, expansion_type> rules;
};

struct GFAGrammarIterator
{
  explicit GFAGrammarIterator(const GFAGrammar& grammar, const std::string& rule_name, bool is_reverse);

  // Returns the next segment in the expansion and its orientation,
  // or an empty string if the expansion is complete.
  std::pair<std::string_view, bool> next();

  // Returns `true` if the iterator is empty.
  // An empty iterator either corresponds to a nonexistent rule or has already
  // returned an empty string.
  bool empty() const { return this->stack.empty(); }

  const GFAGrammar& grammar;

  // Stack of (grammar iterator, is_reverse, number of symbols processed).
  std::vector<std::tuple<GFAGrammar::rule_type, bool, size_t>> stack;
};

//------------------------------------------------------------------------------

/*
  A cache that stores GBWT records larger than `bytes` bytes as `DecompressedRecord`
  and supports faster path extraction from the index.
*/
struct LargeRecordCache
{
  LargeRecordCache(const gbwt::GBWT& index, size_t bytes);

  size_t size() const { return this->cache.size(); }
  gbwt::size_type sequences() const { return this->index.sequences(); }

  gbwt::vector_type extract(gbwt::size_type sequence) const;

  const gbwt::GBWT& index;
  std::unordered_map<gbwt::node_type, gbwt::DecompressedRecord> cache;
};

//------------------------------------------------------------------------------

// Sample (sequence offset, GBWT position) at the start of a node approximately
// every `sample_interval` bp, with the first sample at offset 0.
// If `length` is not nullptr, it will be set to the length of the path.
// Sequence offsets are relative to the path, not the full haplotype.
std::vector<std::pair<size_t, gbwt::edge_type>>
sample_path_positions(const GBZ& gbz, path_handle_t path, size_t sample_interval, size_t* length = nullptr);

//------------------------------------------------------------------------------

// A hasher for gbwt::PathName.
struct PathNameHasher
{
  static size_t hash(gbwt::PathName::path_name_type v)
  {
    return wang_hash_64(v);
  }

  static size_t combine(size_t h, size_t v)
  {
    h ^= v + 0x9e3779b9 + (h << 6) + (h >> 2);
    return h;
  }

  size_t operator() (const gbwt::PathName& key) const
  {
    size_t h = hash(key.sample);
    h = combine(h, hash(key.contig));
    h = combine(h, hash(key.phase));
    h = combine(h, hash(key.count));
    return h;
  }
};

// A hasher for GBWT search states.
struct SearchStateHasher
{
  static size_t hash(gbwt::size_type v)
  {
    return wang_hash_64(v);
  }

  static size_t combine(size_t h, size_t v)
  {
    h ^= v + 0x9e3779b9 + (h << 6) + (h >> 2);
    return h;
  }

  size_t operator() (const gbwt::SearchState& state) const
  {
    size_t h = hash(state.node);
    h = combine(h, hash(state.range.first));
    h = combine(h, hash(state.range.second));
    return h;
  }
};

//------------------------------------------------------------------------------

/*
  Mapping from path names to integers in [0, 64). Depending on the GBWT metadata,
  the mapping may be based on (sample, contig, haplotype), (sample, haplotype),
  or (sample). If there are too many samples, all paths map to 0.

  Path names that map to the same integer are considered parts of the same
  haplotype. We can then use a 64-bit integer for storing subsets of haplotypes.
  The mapping depends on lexicographic order of path names and is therefore
  independent of the order of the paths in the GBWT index.
*/
struct PathIdMap
{
  constexpr static size_t MAX_HAPLOTYPES = 64;

  enum class KeyType { NONE, SAMPLE, SAMPLE_HAPLOTYPE, SAMPLE_CONTIG_HAPLOTYPE };

  // Build a PathIdMap from GBWT metatata. Assigns IDs to each distinguishable
  // combination of path name fields. If there are too many haplotypes we would
  // want to distinguish, produces an empty map.
  //
  // As long as there are MAX_HAPLOTYPES or fewer samples, the map will not be
  // empty.
  explicit PathIdMap(const gbwt::Metadata& metadata);

  // Returns the number of distinct haplotypes in the map.
  // Mapped values are in [0, size()).
  size_t size() const { return this->path_to_id.size(); }

  // Returns the haplotype identifier for the given path name.
  // Returns 0 if the identifier cannot be determined.
  size_t id(const gbwt::PathName& path) const
  {
    gbwt::PathName key = this->mask_name(path);
    auto iter = this->path_to_id.find(key);
    if(iter == this->path_to_id.end()) { return 0; }
    return iter->second;
  }

  // Returns the type of keys used in the mapping.
  KeyType key_type() const { return this->key; }

  // Returns a string representation of the given key type.
  static std::string key_type_str(KeyType key);

  std::unordered_map<gbwt::PathName, size_t, PathNameHasher> path_to_id;
  gbwt::PathName mask;
  KeyType key;

private:
  gbwt::PathName mask_name(const gbwt::PathName& name) const
  {
    return gbwt::PathName
    (
      name.sample & this->mask.sample,
      name.contig & this->mask.contig,
      name.phase & this->mask.phase,
      name.count & this->mask.count
    );
  }

  bool build_map(const std::vector<gbwt::PathName>& sorted_paths);
};

//------------------------------------------------------------------------------

/*
  Extracts the subpath corresponding to the given kmer.
  Assumes that the arguments are valid.

  Offset node_offset of node path[path_offset] is like a position returned by
  KmerIndex. If is_reverse is false, the kmer is on the forward strand, and the
  path extends forward from the position. If it is true, the kmer is on the
  reverse strand, and the path extends backward from the position. In the
  latter case, the returned path is a subpath of the reverse complement of the
  given path.
*/
std::vector<gbwt::node_type>
extract_kmer_path(const GBWTGraph& graph, const std::vector<handle_t>& path, size_t path_offset, size_t node_offset, size_t k, bool is_reverse);

//------------------------------------------------------------------------------

// A simple representation of sequences with string names.
struct FastaSequences
{
  std::vector<std::string> names;
  std::vector<std::vector<char>> sequences;
  std::unordered_map<std::string, size_t> name_to_index;

  // Loads sequences from a FASTA file, clearing any existing sequences.
  // Exceptions:
  //   * `sdsl::simple_sds::CannotOpenFile` if the file cannot be opened.
  //   * `sdsl::simple_sds::InvalidData` if the file cannot be parsed.
  void load_from_file(const std::string& filename);

  // Adds a sequence to the collection.
  // Throws `sdsl::simple_sds::InvalidData` if the name is empty or already exists.
  void add_sequence(const std::string& name, std::vector<char>&& sequence);
};

//------------------------------------------------------------------------------

} // namespace gbwtgraph

#endif // GBWTGRAPH_INTERNAL_H
