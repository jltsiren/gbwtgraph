#include <gbwtgraph/algorithms.h>
#include <gbwtgraph/gfa.h>
#include <gbwtgraph/internal.h>

#include <algorithm>
#include <functional>
#include <limits>
#include <string>
#include <utility>

#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>

namespace gbwtgraph
{

//------------------------------------------------------------------------------

// Global variables.

const std::string GFA_EXTENSION = ".gfa";

// Class constants.

constexpr size_t GFAParsingParameters::APPROXIMATE_NUM_JOBS;
const std::string GFAParsingParameters::DEFAULT_REGEX = ".*";
const std::string GFAParsingParameters::DEFAULT_FIELDS = "C";
const PathSense GFAParsingParameters::DEFAULT_SENSE = PathSense::GENERIC;
const std::string GFAParsingParameters::PAN_SN_REGEX = "(.*)#([0-9]+)#(.*)";
const std::string GFAParsingParameters::PAN_SN_FIELDS = "XSHC";
const PathSense GFAParsingParameters::PAN_SN_SENSE = PathSense::HAPLOTYPE;

const std::vector<std::string> GFAParsingParameters::SUPPORTED_VERSIONS
{
  "1.0", "1.1", "1.2"
};

constexpr size_t GFAExtractionParameters::LARGE_RECORD_BYTES;

//------------------------------------------------------------------------------

GFAParsingParameters::PathNameParsingParameters::PathNameParsingParameters(const std::string& regex, const std::string& fields, PathSense sense) :
  regex(regex), fields(fields), sense(sense)
{
}

//------------------------------------------------------------------------------

// Parse a nonnegative integer, assuming that the string is valid.
std::uint64_t
stoul_unsafe(const std::string& str)
{
  std::uint64_t result = 0;
  for(char c : str) { result = 10 * result + (c - '0'); }
  return result;
}

//------------------------------------------------------------------------------

struct GFAFile
{
  // Memory mapped file.
  int    fd;
  size_t file_size;
  char*  ptr;

  // GFA information.
  bool translate_segment_ids;
  size_t needs_external_sequence;
  size_t max_segment_length, max_path_length;

  // Bit masks for field separators.
  size_t field_end[4];
  size_t subfield_end[4];
  size_t walk_subfield_end[4];

  // Headers: stored header lines and pointers to tags.
  std::vector<std::string> h_lines;
  std::vector<const char*> h_tags;

  // Pointers to line starts.
  std::vector<const char*> s_lines;
  std::vector<const char*> l_lines;
  std::vector<const char*> p_lines;
  std::vector<const char*> w_lines;
  std::vector<const char*> q_lines;

  struct field_type
  {
    const char* begin;
    const char* end;
    size_t      line_num;
    char        type;
    bool        has_next;

    size_t size() const { return this->end - this->begin; }
    bool empty() const { return (this->size() == 0); }

    std::string str() const { return std::string(this->begin, this->end); }
    std::string_view view() const { return std::string_view(this->begin, this->end - this->begin); }
    char front() const { return *(this->begin); }
    char back() const { return *(this->end - 1); }

    // Currently for sequences in segment lines.
    bool is_missing_value() const { return (this->size() == 1 && this->front() == '*'); }

    // For segment orientations in links.
    bool valid_orientation() const { return (this->size() == 1 && (this->back() == '-' || this->back() == '+')); }
    bool is_reverse_orientation() const { return (this->back() == '-'); }

    // For path segment subfields.
    bool valid_path_segment() const { return (this->size() >= 2 && (this->back() == '-' || this->back() == '+')); }
    std::string path_segment() const { return std::string(this->begin, this->end - 1); }
    std::string_view path_segment_view() const { return std::string_view(this->begin, (this->end - 1) - this->begin); }
    bool is_reverse_path_segment() const { return (this->back() == '-'); }

    // Usually the next field/subfield starts at `end + 1`, because `end` points
    // to the separator. Walk subfields include the separator as a part of the field,
    // so they start at `end` instead. Before we go to the first subfield, we must
    // increment `end` (which points to the preceding '\t' before the call).
    void start_walk() { this->end++; }

    // For walk segment subfields.
    bool valid_walk_segment() const { return (this->size() >= 2 && (this->front() == '<' || this->front() == '>')); }
    std::string walk_segment() const { return std::string(this->begin + 1, this->end); }
    std::string_view walk_segment_view() const { return std::string_view(this->begin + 1, this->end - (this->begin + 1)); }
    bool is_reverse_walk_segment() const { return (this->front() == '<'); }
    
    // For tags (always 2 character name, one character type, colon separators) 
    bool valid_tag() const { return this->size() >= 5 && this->begin[2] == ':' && this->begin[4] == ':'; }
    std::string tag_name() const { return std::string(this->begin, this->begin + 2); }
    std::string_view tag_name_view() const { return std::string_view(this->begin, 2); }
    char tag_type() const { return this->begin[3]; }
    std::string tag_value() const { return std::string(this->begin + 5, this->end); }
    std::string_view tag_value_view() const { return std::string_view(this->begin + 5, this->end - (this->begin + 5)); }
  };

  // Memory map and validate a GFA file. The constructor checks that all mandatory
  // fields used for GBWTGraph construction exist and are nonempty.
  // There are no checks for duplicates.
  // Throws `std::runtime_error` on failure.
  GFAFile(const std::string& filename, bool show_progress);

  ~GFAFile();

  size_t size() const { return this->file_size; }
  size_t header_lines() const { return this->h_lines.size(); }
  size_t header_tags() const { return this->h_tags.size(); }
  size_t segments() const { return this->s_lines.size(); }
  size_t links() const { return this->l_lines.size(); }
  size_t paths() const { return this->p_lines.size(); }
  size_t walks() const { return this->w_lines.size(); }
  size_t rules() const { return this->q_lines.size(); }

private:
  // Preprocess a new H-line. Returns an iterator at the start of the next line or
  // throws `std::runtime_error` if the parse failed.
  const char* add_h_line(const char* iter, size_t line_num);
  
  // Preprocess a new S-line. Returns an iterator at the start of the next line or
  // throws `std::runtime_error` if the parse failed.
  const char* add_s_line(const char* iter, size_t line_num);

  // Preprocess a new S-line. Returns an iterator at the start of the next line or
  // throws `std::runtime_error` if the parse failed.
  const char* add_l_line(const char* iter, size_t line_num);

  // Preprocess a new P-line. Returns an iterator at the start of the next line or
  // throws `std::runtime_error` if the parse failed.
  const char* add_p_line(const char* iter, size_t line_num);

  // Preprocess a new W-line (or a Z-line). Returns an iterator at the start of the
  // next line or throws `std::runtime_error` if the parse failed.
  const char* add_w_line(const char* iter, size_t line_num);

  // Preprocess a new Q-line. Returns an iterator at the start of the next line or
  // throws `std::runtime_error` if the parse failed.
  const char* add_q_line(const char* iter, size_t line_num);

  // Throws `std::runtime_error` if the field is invalid.
  void check_field(const field_type& field, const std::string& field_name, bool should_have_next);

  const char* begin() const { return this->ptr; }
  const char* end() const { return this->ptr + this->size(); }

  // Return an iterator to the beginning of the next line.
  const char* next_line(const char* iter) const
  {
    while(iter != this->end() && *iter != '\n') { ++iter; }
    if(iter != this->end()) { ++iter; }
    return iter;
  }

  // Return the first tab-separated field at or after the given position.
  field_type first_field(const char* start, size_t line_num = 0) const
  {
    const char* limit = start;
    while(limit != this->end() && !(this->is_field_end(limit))) { ++limit; }
    return { start, limit, line_num, *start, (limit != this->end() && *limit == '\t') };
  }

  // Return the next tab-separated field, assuming there is one.
  field_type next_field(const field_type& field) const
  {
    const char* limit = field.end + 1;
    while(limit != this->end() && !(this->is_field_end(limit))) { ++limit; }
    return { field.end + 1, limit, field.line_num, field.type, (limit != this->end() && *limit == '\t') };
  }

  // Return the next comma-separated subfield, assuming there is one.
  field_type next_subfield(const field_type& field) const
  {
    const char* limit = field.end + 1;
    while(limit != this->end() && !(this->is_subfield_end(limit))) { ++limit; }
    return { field.end + 1, limit, field.line_num, field.type, (limit != this->end() && *limit == ',') };
  }

  // Return the next walk subfield, assuming there is one.
  // The orientation symbol at the start of the segment is also used as subfield separator.
  field_type next_walk_subfield(const field_type& field) const
  {
    const char* limit = field.end;
    if(limit != this->end() && (*limit == '<' || *limit == '>'))
    {
      do { limit++; }
      while(limit != this->end() && !(this->is_walk_subfield_end(limit)));
    }
    return { field.end, limit, field.line_num, field.type, (limit != this->end() && (*limit == '<' || *limit == '>')) };
  }

  bool is_field_end(const char* iter) const
  {
    unsigned char c = *iter;
    return (this->field_end[c / 64] & (size_t(1) << (c & 0x3F)));
  }

  bool is_subfield_end(const char* iter) const
  {
    unsigned char c = *iter;
    return (this->subfield_end[c / 64] & (size_t(1) << (c & 0x3F)));
  }

  bool is_walk_subfield_end(const char* iter) const
  {
    unsigned char c = *iter;
    return (this->walk_subfield_end[c / 64] & (size_t(1) << (c & 0x3F)));
  }

  void add_field_end(unsigned char c)
  {
    this->field_end[c / 64] |= size_t(1) << (c & 0x3F);
  }

  void add_subfield_end(unsigned char c)
  {
    this->subfield_end[c / 64] |= size_t(1) << (c & 0x3F);
  }

  void add_walk_subfield_end(unsigned char c)
  {
    this->walk_subfield_end[c / 64] |= size_t(1) << (c & 0x3F);
  }

public:
  /*
    Iterate over the H-line tags, calling header_tag() for all tags.
  */
  void for_each_header_tag(const std::function<void(const std::string& name, char type, std::string_view value)>& header_tag) const;
  
  /*
    Iterate over the S-lines, calling segment() for all segments.
  */
  void for_each_segment(const std::function<void(const std::string& name, std::string_view sequence)>& segment) const;

  /*
    Iterate over the S-lines, calling segment() for all segments. Provides
    the sequence if it is stored in the GFA file and external sequence
    information if not. Throws an exception if external sequence information
    cannot be parsed.
  */
  void for_each_segment
  (
    const std::function<void
    (
      const std::string& name, std::string_view sequence,
      const std::string& external_sequence, size_t offset, size_t length
    )>& segment
  ) const;

  /*
    Iterate over the Q-lines, calling rule() for all grammar rules,
    expansion_symbol() for all symbols in the expansions, and finish_rule()
    after parsing each rule.
  */
  void for_each_grammar_rule
  (
    const std::function<void(const std::string& name)>& rule,
    const std::function<void(const std::string& symbol, bool is_reverse)>& expansion_symbol,
    const std::function<void()>& finish_rule
  ) const;

  /*
    Iterate over the L-lines, calling link() for all segments.
  */
 void for_each_link(const std::function<void(const std::string& from, bool from_is_reverse, const std::string& to, bool to_is_reverse)>& link) const;

  /*
    Iterate over the file, calling path_start() for each path.
  */
  void for_each_path_start(const std::function<void(const char* line_start, const std::string& first_segment)>& path_start) const;

  /*
    Iterate over the file, calling path() for the selected paths.
  */
  void for_these_path_names(const std::vector<const char*>& selected_paths, const std::function<void(const std::string& name)>& path) const;

  /*
    Iterate over the file, calling path() for the selected paths,
    path_segment() for each path segment, and finish_path() after
    parsing each path.
  */
  void for_these_paths(const std::vector<const char*>& selected_paths,
                       const std::function<void(const std::string& name)>& path,
                       const std::function<void(const std::string& name, bool is_reverse)>& path_segment,
                       const std::function<void()>& finish_path) const;

  /*
    Iterate over the file, calling walk_start() for each walk.
    The first symbol may be a segment or a rule.
  */
  void for_each_walk_start(const std::function<void(const char* line_start, const std::string& first_symbol)>& walk_start) const;

  /*
    Iterate over the file, calling walk() for the selected walks.
  */
  void for_these_walk_names(const std::vector<const char*>& selected_walks,
                            const std::function<void(const std::string& sample, const std::string& haplotype, const std::string& contig, const std::string& start)>& walk) const;

  /*
    Iterate over the file, calling walk() for the selected walks,
    walk_segment() for each walk segment, and finish_walk() after
    parsing each walk.
  */
  void for_these_walks(const std::vector<const char*>& selected_walks,
                       const std::function<void(const std::string& sample, const std::string& haplotype, const std::string& contig, const std::string& start)>& walk,
                       const std::function<void(const std::string& name, bool is_reverse)>& walk_segment,
                       const std::function<void()>& finish_walk) const;
};

//------------------------------------------------------------------------------

GFAFile::GFAFile(const std::string& filename, bool show_progress) :
  fd(-1), file_size(0), ptr(nullptr),
  translate_segment_ids(false), needs_external_sequence(0),
  max_segment_length(0), max_path_length(0)
{
  if(show_progress)
  {
    std::cerr << "Opening GFA file " << filename << std::endl;
  }

  // Open the file.
  this->fd = ::open(filename.c_str(), O_RDONLY);
  if(this->fd < 0)
  {
    throw std::runtime_error("GFAFile: Cannot open file " + filename);
  }

  // Memory map the file.
  struct stat st;
  if(::fstat(this->fd, &st) < 0)
  {
    throw std::runtime_error("GFAFile: Cannot stat file " + filename);
  }
  this->file_size = st.st_size;

  void* temp_ptr = ::mmap(nullptr, file_size, PROT_READ, MAP_FILE | MAP_SHARED, this->fd, 0);
  if(temp_ptr == MAP_FAILED)
  {
    throw std::runtime_error("GFAFile: Cannot memory map file " + filename);
  }
  ::madvise(temp_ptr, file_size, MADV_SEQUENTIAL); // We will be making sequential passes over the data.
  this->ptr = static_cast<char*>(temp_ptr);

  // Mark characters indicating field/subfield end. This could depend on the GFA version.
  // TODO: If that happens, we need variables for field/subfield separators.
  this->field_end[0] = 0; this->field_end[1] = 0;
  this->field_end[2] = 0; this->field_end[3] = 0;
  this->add_field_end('\n'); this->add_field_end('\t');
  this->subfield_end[0] = 0; this->subfield_end[1] = 0;
  this->subfield_end[2] = 0; this->subfield_end[3] = 0;
  this->add_subfield_end('\n'); this->add_subfield_end('\t'); this->add_subfield_end(',');
  this->walk_subfield_end[0] = 0; this->walk_subfield_end[1] = 0;
  this->walk_subfield_end[2] = 0; this->walk_subfield_end[3] = 0;
  this->add_walk_subfield_end('\n'); this->add_walk_subfield_end('\t');
  this->add_walk_subfield_end('<'); this->add_walk_subfield_end('>');

  // Preprocess and validate the file.
  double start = gbwt::readTimer();
  if(show_progress)
  {
    std::cerr << "Validating GFA file " << filename << std::endl;
  }
  const char* iter = this->begin();
  size_t line_num = 0, unknown_lines = 0;
  while(iter != this->end())
  {
    switch(*iter)
    {
    case 'H':
      iter = this->add_h_line(iter, line_num);
      break;
    case 'S':
      iter = this->add_s_line(iter, line_num);
      break;
    case 'L':
      iter = this->add_l_line(iter, line_num);
      break;
    case 'P':
      iter = this->add_p_line(iter, line_num);
      break;
    case 'Z': // Fall through; deprecated compressed walks.
    case 'W':
      iter = this->add_w_line(iter, line_num);
      break;
    case 'Q':
      iter = this->add_q_line(iter, line_num);
      break;
    default:
      iter = this->next_line(iter);
      unknown_lines++;
      break;
    }
    if(iter == nullptr) { return; }
    line_num++;
  }

  if(show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Found "
      << this->segments() << " segments ("
      << this->needs_external_sequence << " with external sequence), "
      << this->links() << " links, "
      << this->paths() << " paths, "
      << this->walks() << " walks, and "
      << this->rules() << " rules in " << seconds << " seconds" << std::endl;
    if(unknown_lines > 0)
    {
      std::cerr << "Skipped " << unknown_lines << " lines of unknown type" << std::endl;
    }
  }
}

GFAFile::~GFAFile()
{
  if(this->ptr != nullptr)
  {
    ::munmap(static_cast<void*>(this->ptr), this->file_size);
    this->file_size = 0;
    this->ptr = nullptr;
  }
  if(this->fd >= 0)
  {
    ::close(this->fd);
    this->fd = -1;
  }
}

const char*
GFAFile::add_h_line(const char* iter, size_t line_num)
{
  const char* line_start = iter;
  
  // Skip the record type field.
  field_type field = this->first_field(iter, line_num);
  this->check_field(field, "record type", true);
  
  while(field.has_next)
  {
    // Look at the tags.
    field = this->next_field(field);
    if(!field.valid_tag())
    {
      throw std::runtime_error("GFAFile: Invalid header tag " + field.str() + " on line " + std::to_string(line_num));
    }
    // Save them all.
    h_tags.push_back(field.begin);
  }

  // Store the header line for GraphName parsing.
  const char* next = this->next_line(field.end);
  std::string line(line_start, next - line_start);
  if(line.back() == '\n') { line.pop_back(); }
  this->h_lines.push_back(line);

  return next;
}

const char*
GFAFile::add_s_line(const char* iter, size_t line_num)
{
  this->s_lines.push_back(iter);

  // Skip the record type field.
  field_type field = this->first_field(iter, line_num);
  this->check_field(field, "record type", true);

  // Segment name field.
  field = this->next_field(field);
  this->check_field(field, "segment name", true);
  std::string name = field.str();
  if(!(this->translate_segment_ids))
  {
    auto parse = parse_unsigned<nid_t>(name);
    if(!parse.second || parse.first == 0) { this->translate_segment_ids = true; }
  }

  // Sequence field.
  field = this->next_field(field);
  this->check_field(field, "sequence", false);
  if(field.is_missing_value()) { this->needs_external_sequence++; }
  this->max_segment_length = std::max(this->max_segment_length, field.size());

  return this->next_line(field.end);
}

const char*
GFAFile::add_l_line(const char* iter, size_t line_num)
{
  this->l_lines.push_back(iter);

  // Skip the record type field.
  field_type field = this->first_field(iter, line_num);
  this->check_field(field, "record type", true);

  // Source segment field.
  field = this->next_field(field);
  this->check_field(field, "source segment", true);

  // Source orientation field.
  field = this->next_field(field);
  this->check_field(field, "source orientation", true);
  if(!(field.valid_orientation()))
  {
    throw std::runtime_error("GFAFile: Invalid source orientation " + field.str() + " on line " + std::to_string(line_num));
  }

  // Destination segment field.
  field = this->next_field(field);
  this->check_field(field, "destination segment", true);

  // Destination orientation field.
  field = this->next_field(field);
  this->check_field(field, "destination orientation", false);
  if(!(field.valid_orientation()))
  {
    throw std::runtime_error("GFAFile: Invalid destination orientation " + field.str() + " on line " + std::to_string(line_num));
  }

  return this->next_line(field.end);
}

const char*
GFAFile::add_p_line(const char* iter, size_t line_num)
{
  this->p_lines.push_back(iter);

  // Skip the record type field.
  field_type field = this->first_field(iter, line_num);
  this->check_field(field, "record type", true);

  // Path name field.
  field = this->next_field(field);
  this->check_field(field, "path name", true);

  // Segment names field.
  size_t path_length = 0;
  do
  {
    field = this->next_subfield(field);
    if(!(field.valid_path_segment()))
    {
      throw std::runtime_error("GFAFile: Invalid path segment " + field.str() + " on line " + std::to_string(line_num));
    }
    path_length++;
  }
  while(field.has_next);
  if(path_length == 0)
  {
    throw std::runtime_error("GFAFile: The path on line " + std::to_string(line_num) + " is empty");
  }
  this->max_path_length = std::max(this->max_path_length, path_length);

  return this->next_line(field.end);
}

const char*
GFAFile::add_w_line(const char* iter, size_t line_num)
{
  this->w_lines.push_back(iter);

  // Skip the record type field.
  field_type field = this->first_field(iter, line_num);
  this->check_field(field, "record type", true);

  // Sample name field.
  field = this->next_field(field);
  this->check_field(field, "sample name", true);

  // Haplotype index field.
  field = this->next_field(field);
  this->check_field(field, "haplotype index", true);

  // Contig name field.
  field = this->next_field(field);
  this->check_field(field, "contig name", true);

  // Start position field.
  field = this->next_field(field);
  this->check_field(field, "start position", true);

  // Skip the end position field.
  field = this->next_field(field);
  this->check_field(field, "end position", true);

  // TODO: The estimated length is wrong for compressed walks. But we cannot determine
  // the true length, as GFA provides no guarantees that grammar rules are defined
  // before their use.

  // Segment names field.
  size_t path_length = 0;
  field.start_walk();
  do
  {
    field = this->next_walk_subfield(field);
    if(!(field.valid_walk_segment()))
    {
      throw std::runtime_error("GFAFile: Invalid walk segment " + field.str() + " on line " + std::to_string(line_num));
    }
    path_length++;
  }
  while(field.has_next);
  if(path_length == 0)
  {
    throw std::runtime_error("GFAFile: The walk on line " + std::to_string(line_num) + " is empty");
  }
  this->max_path_length = std::max(this->max_path_length, path_length);

  return this->next_line(field.end);
}

const char*
GFAFile::add_q_line(const char* iter, size_t line_num)
{
  this->q_lines.push_back(iter);

  // Skip the record type field.
  field_type field = this->first_field(iter, line_num);
  this->check_field(field, "record type", true);

  // Rule name field.
  field = this->next_field(field);
  this->check_field(field, "rule name", true);

  // Expansion field.
  size_t expansion_length = 0;
  field.start_walk();
  do
  {
    field = this->next_walk_subfield(field);
    if(!(field.valid_walk_segment()))
    {
      throw std::runtime_error("GFAFile: Invalid expansion segment " + field.str() + " on line " + std::to_string(line_num));
    }
    expansion_length++;
  }
  while(field.has_next);
  if(expansion_length == 0)
  {
    throw std::runtime_error("GFAFile: The expansion on line " + std::to_string(line_num) + " is empty");
  }
  // TODO: Do we need to keep track of expansion lengths?

  return this->next_line(iter);
}

void
GFAFile::check_field(const field_type& field, const std::string& field_name, bool should_have_next)
{
  if(field.empty())
  {
    throw std::runtime_error("GFAFile: " + std::string(field.type, 1) + "-line " + std::to_string(field.line_num) + " has no " + field_name);
  }
  if(should_have_next && !(field.has_next))
  {
    throw std::runtime_error("GFAFile: " + std::string(field.type, 1) + "-line " + std::to_string(field.line_num) + " ended after " + field_name);
  }
}

//------------------------------------------------------------------------------

void
GFAFile::for_each_header_tag(const std::function<void(const std::string& name, char type, std::string_view value)>& header_tag) const
{
  for(const char* iter : this->h_tags)
  {
    // The tag is a field
    field_type field = this->first_field(iter);
    
    // Show its pieces to the function
    header_tag(field.tag_name(), field.tag_type(), field.tag_value_view());
  }
}

void
GFAFile::for_each_segment(const std::function<void(const std::string& name, std::string_view sequence)>& segment) const
{
  for(const char* iter : this->s_lines)
  {
    // Skip the record type field.
    field_type field = this->first_field(iter);

    // Segment name field.
    field = this->next_field(field);
    std::string name = field.str();

    // Sequence field.
    field = this->next_field(field);
    std::string_view sequence = field.view();
    segment(name, sequence);
  }
}

void
GFAFile::for_each_segment
(
  const std::function<void
  (
    const std::string& name, std::string_view sequence,
    const std::string& external_sequence, size_t offset, size_t length
  )>& segment
) const {
  for(const char* iter : this->s_lines)
  {
    // Skip the record type field.
    field_type field = this->first_field(iter);

    // Segment name field.
    field = this->next_field(field);
    std::string name = field.str();

    // Sequence field.
    field = this->next_field(field);
    std::string_view sequence = field.view();

    // If the sequence is missing, parse external sequence information from tags.
    std::string external_sequence;
    size_t offset = std::numeric_limits<size_t>::max();
    size_t length = std::numeric_limits<size_t>::max();
    if(field.is_missing_value())
    {
      sequence = std::string_view();
      while(field.has_next)
      {
        // All remaining fields should be tags, but we ignore malformed fields.
        field = this->next_field(field);
        if(!(field.valid_tag())) { continue; }
        if(field.tag_name() == "sn" && field.tag_type() == 'Z') { external_sequence = field.tag_value(); }
        else if(field.tag_name() == "so" && field.tag_type() == 'i')
        {
          auto parse = parse_unsigned<size_t>(field.tag_value_view());
          if(parse.second) { offset = parse.first; }
        }
        else if(field.tag_name() == "LN" && field.tag_type() == 'i')
        {
          auto parse = parse_unsigned<size_t>(field.tag_value_view());
          if(parse.second) { length = parse.first; }
        }
      }
      if(external_sequence.empty() || offset == std::numeric_limits<size_t>::max() || length == std::numeric_limits<size_t>::max())
      {
        std::string msg = "Missing external sequence information for segment " + name + " on line " + std::to_string(field.line_num);
        throw std::runtime_error(msg);
      }
    }

    segment(name, sequence, external_sequence, offset, length);
  }
}

void
GFAFile::for_each_grammar_rule
(
  const std::function<void(const std::string& name)>& rule,
  const std::function<void(const std::string& symbol, bool is_reverse)>& expansion_symbol,
  const std::function<void()>& finish_rule
) const
{
  for(const char* iter : this->q_lines)
  {
    // Skip the record type field.
    field_type field = this->first_field(iter);

    // Rule name field.
    field = this->next_field(field);
    std::string name = field.str();
    rule(name);

    // Expansion field.
    field.start_walk();
    do
    {
      field = this->next_walk_subfield(field);
      std::string symbol = field.walk_segment();
      expansion_symbol(symbol, field.is_reverse_walk_segment());
    }
    while(field.has_next);

    finish_rule();
  }
}

void
GFAFile::for_each_link(const std::function<void(const std::string& from, bool from_is_reverse, const std::string& to, bool to_is_reverse)>& link) const
{
  for(const char* iter : this->l_lines)
  {
    // Skip the record type field.
    field_type field = this->first_field(iter);

    // Source segment field.
    field = this->next_field(field);
    std::string from = field.str();

    // Source orientation field.
    field = this->next_field(field);
    bool from_is_reverse = field.is_reverse_orientation();

    // Destination segment field.
    field = this->next_field(field);
    std::string to = field.str();

    // Destination orientation field.
    field = this->next_field(field);
    bool to_is_reverse = field.is_reverse_orientation();

    link(from, from_is_reverse, to, to_is_reverse);
  }
}

//------------------------------------------------------------------------------

void
GFAFile::for_each_path_start(const std::function<void(const char* line_start, const std::string& first_segment)>& path_start) const
{
  for(const char* iter : this->p_lines)
  {
    const char* line_start = iter;

    // Skip the record type field and the path name field.
    field_type field = this->first_field(iter);
    field = this->next_field(field);

    // First segment.
    field = this->next_subfield(field);
    std::string first_segment = field.path_segment();
    path_start(line_start, first_segment);
  }
}

void
GFAFile::for_these_path_names(const std::vector<const char*>& selected_paths, const std::function<void(const std::string& name)>& path) const
{
  for(const char* iter : selected_paths)
  {
    // Skip the record type field.
    field_type field = this->first_field(iter);

    // Path name field.
    field = this->next_field(field);
    std::string path_name = field.str();
    path(path_name);
  }
}

void
GFAFile::for_these_paths(const std::vector<const char*>& selected_paths,
                         const std::function<void(const std::string& name)>& path,
                         const std::function<void(const std::string& name, bool is_reverse)>& path_segment,
                         const std::function<void()>& finish_path) const
{
  for(const char* iter : selected_paths)
  {
    // Skip the record type field.
    field_type field = this->first_field(iter);

    // Path name field.
    field = this->next_field(field);
    path(field.str());

    // Segment names field.
    do
    {
      field = this->next_subfield(field);
      std::string segment_name = field.path_segment();
      path_segment(segment_name, field.is_reverse_path_segment());
    }
    while(field.has_next);

    finish_path();
  }
}

//------------------------------------------------------------------------------

void
GFAFile::for_each_walk_start(const std::function<void(const char* line_start, const std::string& first_segment)>& walk_start) const
{
  for(const char* iter : this->w_lines)
  {
    const char* line_start = iter;

    // Skip the record type field and metadata fields.
    field_type field = this->first_field(iter);
    field = this->next_field(field); // Sample.
    field = this->next_field(field); // Haplotype.
    field = this->next_field(field); // Contig.
    field = this->next_field(field); // Start.
    field = this->next_field(field); // End.

    // First segment.
    field.start_walk();
    field = this->next_walk_subfield(field);
    std::string first_segment = field.walk_segment();
    walk_start(line_start, first_segment);
  }
}

void
GFAFile::for_these_walk_names(const std::vector<const char*>& selected_walks,
                              const std::function<void(const std::string& sample, const std::string& haplotype, const std::string& contig, const std::string& start)>& walk) const
{
  for(const char* iter : selected_walks)
  {
    // Skip the record type field.
    field_type field = this->first_field(iter);

    // Sample field.
    field = this->next_field(field);
    std::string sample = field.str();

    // Haplotype field.
    field = this->next_field(field);
    std::string haplotype = field.str();

    // Contig field.
    field = this->next_field(field);
    std::string contig = field.str();

    // Start field.
    field = this->next_field(field);
    std::string start = field.str();

    walk(sample, haplotype, contig, start);
  }
}

void
GFAFile::for_these_walks(const std::vector<const char*>& selected_walks,
                         const std::function<void(const std::string& sample, const std::string& haplotype, const std::string& contig, const std::string& start)>& walk,
                         const std::function<void(const std::string& name, bool is_reverse)>& walk_segment,
                         const std::function<void()>& finish_walk) const
{
  for(const char* iter : selected_walks)
  {
    // Skip the record type field.
    field_type field = this->first_field(iter);

    // Sample field.
    field = this->next_field(field);
    std::string sample = field.str();

    // Haplotype field.
    field = this->next_field(field);
    std::string haplotype = field.str();

    // Contig field.
    field = this->next_field(field);
    std::string contig = field.str();

    // Start field.
    field = this->next_field(field);
    std::string start = field.str();

    walk(sample, haplotype, contig, start);

    // Skip the end field.
    field = this->next_field(field);

    // Segment names field.
    field.start_walk();
    do
    {
      field = this->next_walk_subfield(field);
      std::string segment_name = field.walk_segment();
      walk_segment(segment_name, field.is_reverse_walk_segment());
    }
    while(field.has_next);

    finish_walk();
  }
}

//------------------------------------------------------------------------------

void
check_gfa_file(const GFAFile& gfa_file, const GFAParsingParameters& parameters)
{
  std::unordered_set<std::string> supported_versions
  (
    GFAParsingParameters::SUPPORTED_VERSIONS.begin(), GFAParsingParameters::SUPPORTED_VERSIONS.end()
  );
  gfa_file.for_each_header_tag([&](const std::string& name, char type, std::string_view value)
  {
    if(name == "VN" && type == 'Z')
    {
      std::string gfa_version = std::string(value);
      if(supported_versions.find(gfa_version) == supported_versions.end())
      {
        std::cerr << "Warning: Unfamiliar GFA version: " << gfa_version << std::endl;
      }
    }
  });

  if(gfa_file.segments() == 0)
  {
    throw std::runtime_error("No segments in the GFA file");
  }
  if(gfa_file.paths() > 0)
  {
    if(parameters.show_progress)
    {
      std::cerr << "Storing generic paths as sample " << GENERIC_PATH_SAMPLE_NAME << std::endl;
    }
  }
  if(gfa_file.paths() == 0 && gfa_file.walks() == 0)
  {
    throw std::runtime_error("No paths or walks in the GFA file");
  }
}

gbwt::size_type
determine_batch_size(const GFAFile& gfa_file, const GFAParsingParameters& parameters)
{
  gbwt::size_type batch_size = parameters.batch_size;
  if(parameters.automatic_batch_size)
  {
    gbwt::size_type min_size = gbwt::DynamicGBWT::MIN_SEQUENCES_PER_BATCH * (gfa_file.max_path_length + 1);
    batch_size = std::max(min_size, batch_size);
    batch_size = std::min(static_cast<gbwt::size_type>(gfa_file.size()), batch_size);
  }
  if(parameters.show_progress)
  {
    std::cerr << "GBWT insertion batch size: " << batch_size << " nodes" << std::endl;
  }
  return batch_size;
}

struct ConstructionJob
{
  size_t num_nodes;
  size_t id;
  std::vector<const char*> p_lines;
  std::vector<const char*> w_lines;

  // Largest jobs first.
  bool operator<(const ConstructionJob& another) const
  {
    return (this->num_nodes > another.num_nodes);
  }
};

//------------------------------------------------------------------------------

// NaiveGraph construction may throw std::runtime_error on error.
// FastaSequences may also throw Simple-SDS exceptions, which are subclasses of std::runtime_error.
std::unique_ptr<NaiveGraph>
parse_segments(const GFAFile& gfa_file, const GFAParsingParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Parsing segments" << std::endl;
  }

  // Determine if we need external sequences or translation.
  bool translate = false;
  size_t max_node_length = (parameters.max_node_length == 0 ? std::numeric_limits<size_t>::max() : parameters.max_node_length);
  FastaSequences external_sequences;
  std::unique_ptr<NaiveGraph> result(new NaiveGraph());
  if(gfa_file.needs_external_sequence > 0)
  {
    if(gfa_file.translate_segment_ids)
    {
      throw std::runtime_error("Cannot use external sequences with non-integer segment ids");
    }
    if(parameters.fasta_file.empty())
    {
      throw std::runtime_error("GFA segments have external sequences, but no FASTA file was provided");
    }
    if(parameters.show_progress)
    {
      std::cerr << "Loading external sequences from " << parameters.fasta_file << std::endl;
    }
    external_sequences.load_from_file(parameters.fasta_file);
    size_t total_length = 0;
    for(auto& superstring : external_sequences.sequences)
    {
      total_length += superstring.size();
      result->add_superstring(std::move(superstring));
    }
    if(parameters.show_progress)
    {
      std::cerr << "Loaded " << external_sequences.sequences.size() << " sequences of total length " << total_length << std::endl;
    }
  }
  else if(gfa_file.max_segment_length > max_node_length)
  {
    translate = true;
    if(parameters.show_progress)
    {
      std::cerr << "Breaking segments into " << max_node_length << " bp nodes" << std::endl;
    }
  }
  else if(gfa_file.translate_segment_ids)
  {
    translate = true;
    if(parameters.show_progress)
    {
      std::cerr << "Translating segment ids into valid node ids" << std::endl;
    }
  }

  // Create the nodes, possibly using external sequences or translating the segments.
  if(gfa_file.needs_external_sequence > 0)
  {
    gfa_file.for_each_segment
    (
      [&]
      (
        const std::string& name, std::string_view sequence,
        const std::string& external_sequence, size_t offset, size_t length
      )
      {
        nid_t node_id = stoul_unsafe(name);
        if(sequence.empty())
        {
          auto iter = external_sequences.name_to_index.find(external_sequence);
          if(iter == external_sequences.name_to_index.end())
          {
            std::string msg = "External sequence " + external_sequence + " not found for segment " + name;
            throw std::runtime_error(msg);
          }
          result->create_dedup_node(node_id, iter->second, offset, length);
        }
        else
        {
          result->create_node(node_id, sequence);
        }
      }
    );
  }
  else
  {
    gfa_file.for_each_segment([&](const std::string& name, std::string_view sequence)
    {
      if(translate)
      {
        result->translate_segment(name, sequence, max_node_length);
      }
      else
      {
        nid_t id = stoul_unsafe(name);
        result->create_node(id, sequence);
      }
    });
  }

  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Parsed " << result->get_node_count() << " nodes in " << seconds << " seconds" << std::endl;
  }
  return result;
}

GFAGrammar
parse_grammar_rules(const GFAFile& gfa_file, const NaiveGraph& graph, const GFAParsingParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Parsing grammar rules" << std::endl;
  }

  GFAGrammar result;
  std::string rule_name;
  GFAGrammar::expansion_type expansion;
  gfa_file.for_each_grammar_rule
  (
    [&](const std::string& name)
    {
      rule_name = name;
    },
    [&](const std::string& symbol, bool is_reverse)
    {
      expansion.emplace_back(symbol, is_reverse);
    },
    [&]()
    {
      bool success = result.insert(std::move(rule_name), std::move(expansion));
      if(!success)
      {
        throw std::runtime_error("Duplicate grammar rule " + rule_name);
      }
      expansion.clear(); // The insertion should have moved the expansion.
    }
  );
  result.validate(graph); // Throws on error.

  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Parsed " << result.size() << " rules in " << seconds << " seconds" << std::endl;
  }
  return result;
}

// NaiveGraph construction may throw std::runtime_error on error.
void
parse_links(const GFAFile& gfa_file, NaiveGraph& graph, const GFAParsingParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Parsing links" << std::endl;
  }

  size_t edge_count = 0;
  gfa_file.for_each_link([&](const std::string& from, bool from_is_reverse, const std::string& to, bool to_is_reverse)
  {
    std::pair<nid_t, nid_t> from_nodes = graph.translate(from);
    if(from_nodes == NaiveGraph::no_translation())
    {
      throw std::runtime_error("Invalid source segment " + from);
    }
    std::pair<nid_t, nid_t> to_nodes = graph.translate(to);
    if(to_nodes == NaiveGraph::no_translation())
    {
      throw std::runtime_error("Invalid destination segment " + to);
    }
    nid_t from_node = (from_is_reverse ? from_nodes.first : from_nodes.second - 1);
    nid_t to_node = (to_is_reverse ? to_nodes.second - 1 : to_nodes.first);
    graph.create_edge(gbwt::Node::encode(from_node, from_is_reverse), gbwt::Node::encode(to_node, to_is_reverse));
    edge_count++;
  });

  // Add edges inside segments if necessary.
  if(graph.uses_translation())
  {
    for(auto iter = graph.translation_begin(); iter != graph.translation_end(); ++iter)
    {
      for(nid_t id = iter->second.first; id + 1 < iter->second.second; id++)
      {
        graph.create_edge(gbwt::Node::encode(id, false), gbwt::Node::encode(id + 1, false));
        edge_count++;
      }
    }
  }

  // Get rid of duplicate edges if the GFA graph had them.
  graph.remove_duplicate_edges();

  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Parsed " << edge_count << " edges in " << seconds << " seconds" << std::endl;
  }
}

std::unordered_map<std::string, std::string>
parse_header_tags(const GFAFile& gfa_file, const GFAParsingParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Parsing GFA header tags" << std::endl;
  }
  
  // This will map from GBWT tag name to tag value
  std::unordered_map<std::string, std::string> result;
  
  // This happens just once, no jobs.
  gfa_file.for_each_header_tag([&](const std::string& name, char type, std::string_view value)
  {
    if(name == REFERENCE_SAMPLE_LIST_GFA_TAG)
    {
      // We need this list of reference samples to be part of the GBWT too.
      if(type != 'Z')
      {
        // It's not the type we want. Bail out.
        // TODO: Maybe tolerate other people using this tag name?
        throw std::runtime_error("Expected GFA header tag " + name +
                                 " to have type Z, not type " + std::string(1, type));
      }

      // Convert value to set to value to get the canonical order for the reference samples.
      auto ref_samples = parse_reference_samples_tag(value);
      std::string canonical_value = compose_reference_samples_tag(ref_samples);
      result[REFERENCE_SAMPLE_LIST_GBWT_TAG] = canonical_value;
    }
  });
  
  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Parsed header tags in " << seconds << " seconds" << std::endl;
  }
  return result;
}

gbwt::Metadata
parse_metadata(const GFAFile& gfa_file, const std::vector<ConstructionJob>& jobs, MetadataBuilder& metadata, const GFAParsingParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Parsing metadata" << std::endl;
  }

  for(size_t i = 0; i < jobs.size(); i++)
  {
    // Parse paths.
    gfa_file.for_these_path_names(jobs[i].p_lines, [&](const std::string& name)
    {
      metadata.add_path(name, jobs[i].id);
    });
    // Parse walks.
    gfa_file.for_these_walk_names(jobs[i].w_lines, [&](const std::string& sample, const std::string& haplotype, const std::string& contig, const std::string& start)
    {
      metadata.add_walk(sample, haplotype, contig, start, jobs[i].id);
    });
  }

  gbwt::Metadata result = metadata.get_metadata();
  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Metadata: "; gbwt::operator<<(std::cerr, result) << std::endl;
    std::cerr << "Parsed metadata in " << seconds << " seconds" << std::endl;
  }
  return result;
}

std::unique_ptr<gbwt::GBWT>
parse_paths(const GFAFile& gfa_file, const std::vector<ConstructionJob>& jobs, const NaiveGraph& graph, const GFAGrammar& grammar, const GFAParsingParameters& parameters, gbwt::size_type node_width, gbwt::size_type batch_size)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Indexing paths/walks" << std::endl;
  }

  // Prepare for GBWT construction.
  gbwt::Verbosity::set(gbwt::Verbosity::SILENT);
  size_t parallel_jobs = std::max(parameters.parallel_jobs, size_t(1));
  omp_set_num_threads(parallel_jobs);
  std::vector<gbwt::GBWT> partial_indexes(jobs.size());
  std::vector<gbwt::vector_type> current_paths(parallel_jobs);

  auto add_segment = [&](const std::string& name, bool is_reverse)
  {
    std::pair<nid_t, nid_t> range = graph.translate(name);
    if(range == NaiveGraph::no_translation())
    {
      throw std::runtime_error("Invalid segment " + name);
    }
    gbwt::vector_type& current_path = current_paths[omp_get_thread_num()];
    if(is_reverse)
    {
      for(nid_t id = range.second; id > range.first; id--)
      {
        current_path.push_back(gbwt::Node::encode(id - 1, is_reverse));
      }
    }
    else
    {
      for(nid_t id = range.first; id < range.second; id++)
      {
        current_path.push_back(gbwt::Node::encode(id, is_reverse));
      }
    }
  };
  auto add_expansion = [&](const std::string& name, bool is_reverse)
  {
    GFAGrammarIterator iter = grammar.iter(name, is_reverse);
    if(iter.empty())
    {
      add_segment(name, is_reverse);
    }
    else
    {
      for(auto segment = iter.next(); !segment.first.empty(); segment = iter.next())
      {
        add_segment(std::string(segment.first), segment.second);
      }
    }
  };

  // Build the partial indexes in parallel.
  #pragma omp parallel for schedule(dynamic, 1)
  for(size_t i = 0; i < jobs.size(); i++)
  {
    double job_start = gbwt::readTimer();
    if(parameters.show_progress)
    {
      #pragma omp critical
      {
        std::cerr << "Starting job " << i << " ("
          << jobs[i].num_nodes << " nodes, "
          << jobs[i].p_lines.size() << " paths, "
          << jobs[i].w_lines.size() << " walks)" << std::endl;
      }
    }
    gbwt::GBWTBuilder builder(node_width, batch_size, parameters.sample_interval);
    size_t thread_num = omp_get_thread_num();
    try
    {
      gfa_file.for_these_paths(jobs[i].p_lines, [&](const std::string&) {}, add_segment, [&]()
      {
        builder.insert(current_paths[thread_num], true);
        current_paths[thread_num].clear();
      });
      gfa_file.for_these_walks(jobs[i].w_lines, [&](const std::string&, const std::string&, const std::string&, const std::string&) {}, add_expansion, [&]()
      {
        builder.insert(current_paths[thread_num], true);
        current_paths[thread_num].clear();
      });
    }
    catch(const std::runtime_error& e)
    {
      std::cerr << "Error: " << e.what() << std::endl;
      std::exit(EXIT_FAILURE);
    }
    builder.finish();
    // Order the partial indexes by original ids (minimum node ids) to make the construction deterministic.
    partial_indexes[jobs[i].id] = gbwt::GBWT(builder.index);
    // Deleting a dynamic GBWT is a bit expensive, so we do it manually to include it in the measured time.
    builder.index = gbwt::DynamicGBWT();
    if(parameters.show_progress)
    {
      double seconds = gbwt::readTimer() - job_start;
      #pragma omp critical
      {
        std::cerr << "Finished job " << i << " in " << seconds << " seconds" << std::endl;
      }
    }
  }

  // Merge the indexes.
  if(parameters.show_progress)
  {
    std::cerr << "Merging partial indexes" << std::endl;
  }
  std::unique_ptr<gbwt::GBWT> result(new gbwt::GBWT(partial_indexes));
  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Indexed " << gfa_file.paths() << " paths and " << gfa_file.walks() << " walks in " << seconds << " seconds" << std::endl;
  }

  return result;
}

//------------------------------------------------------------------------------

std::vector<ConstructionJob>
determine_jobs(const GFAFile& gfa_file, const NaiveGraph& graph, const GFAGrammar& grammar, const GFAParsingParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Creating jobs" << std::endl;
  }

  // Determine the jobs.
  size_t target_size = graph.get_node_count() / std::max(size_t(1), parameters.approximate_num_jobs);
  ConstructionJobs jobs = gbwt_construction_jobs(graph, target_size);
  std::vector<ConstructionJob> result;
  for(size_t i = 0; i < jobs.size(); i++)
  {
    result.push_back({ jobs.job_size(i), i, {}, {} });
  }

  // Assign P-lines, W-lines, and Z-lines to jobs.
  gfa_file.for_each_path_start([&](const char* line_start, const std::string& first_segment)
  {
    nid_t node_id = graph.translate(first_segment).first; // 0 on failure.
    size_t job_id = jobs.job(node_id);
    if(job_id < jobs.size())
    {
      result[job_id].p_lines.push_back(line_start);
    }
    else
    {
      throw std::runtime_error("Invalid path segment " + first_segment);
    }
  });
  gfa_file.for_each_walk_start([&](const char* line_start, const std::string& first_symbol)
  {
    // Use the grammar to determine if the symbol is a rule or a segment.
    std::string first_segment = grammar.first_segment(first_symbol);
    nid_t node_id = graph.translate(first_segment).first; // 0 on failure.
    size_t job_id = jobs.job(node_id);
    if(job_id < jobs.size())
    {
      result[job_id].w_lines.push_back(line_start);
    }
    else
    {
      throw std::runtime_error("Invalid walk segment " + first_segment);
    }
  });

  // Sort the jobs to process largest ones first.
  std::sort(result.begin(), result.end());

  // Delete temporary structures before reporting time, as some structures are a bit complex.
  size_t num_components = jobs.components();
  jobs.clear();
  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Created " << result.size() << " jobs for " << num_components << " components in " << seconds << " seconds" << std::endl;
  }
  return result;
}

//------------------------------------------------------------------------------

std::pair<std::unique_ptr<gbwt::GBWT>, std::unique_ptr<NaiveGraph>>
gfa_to_gbwt(const std::string& gfa_filename, const GFAParsingParameters& parameters)
{
  // Metadata handling.
  MetadataBuilder metadata;
  for(auto& format : parameters.path_name_formats)
  {
    metadata.add_path_name_format(format.regex, format.fields, format.sense);
  }

  // GFA parsing.
  GFAFile gfa_file(gfa_filename, parameters.show_progress);
  check_gfa_file(gfa_file, parameters);

  // Adjust batch size by GFA size and maximum path length.
  gbwt::size_type batch_size = determine_batch_size(gfa_file, parameters);

  // Parse segments and determine node width for buffers.
  std::unique_ptr<NaiveGraph> graph = parse_segments(gfa_file, parameters);
  gbwt::size_type node_width = sdsl::bits::length(gbwt::Node::encode(graph->max_node_id(), true));

  // Parse grammar rules.
  GFAGrammar grammar = parse_grammar_rules(gfa_file, *graph, parameters);
  // Add possible GraphName data from the headers to NaiveGraph.
  GraphName name(gfa_file.h_lines);
  graph->set_graph_name(name);

  // Parse links and create jobs.
  parse_links(gfa_file, *graph, parameters);
  std::vector<ConstructionJob> jobs = determine_jobs(gfa_file, *graph, grammar, parameters);

  // Build the GBWT index.
  gbwt::Metadata final_metadata = parse_metadata(gfa_file, jobs, metadata, parameters);
  std::unique_ptr<gbwt::GBWT> gbwt_index = parse_paths(gfa_file, jobs, *graph, grammar, parameters, node_width, batch_size);
  gbwt_index->addMetadata();
  gbwt_index->metadata = final_metadata;
  
  // We can't quite parse the GFA tags to a gbwt::Tags because we would mess up
  // the source tagging.
  for(auto& kv : parse_header_tags(gfa_file, parameters))
  {
    // Apply all the tags to our GBWT ourselves.
    gbwt_index->tags.set(kv.first, kv.second);
  }
  
  return std::make_pair(std::move(gbwt_index), std::move(graph));
}

//------------------------------------------------------------------------------

std::string
GFAExtractionParameters::mode_name(path_mode mode)
{
  switch(mode)
  {
    case mode_default:
      return "default";
    case mode_pan_sn:
      return "pan-sn";
    case mode_ref_only:
      return "ref-only";
  }
  return "unknown"; // This should not happen.
}

GFAExtractionParameters::path_mode
GFAExtractionParameters::get_mode(const std::string& name)
{
  if(name == "default") { return mode_default; }
  if(name == "pan-sn") { return mode_pan_sn; }
  if(name == "ref-only") { return mode_ref_only; }
  throw std::runtime_error(std::string("Invalid path extraction mode: ") + name);
}

//------------------------------------------------------------------------------

// Cache segment names and lengths (in nodes). Assume that segment names are short enough
// that small string optimization avoids unnecessary memory allocations.
struct SegmentCache
{
  SegmentCache(const GBWTGraph& graph, bool use_translation) :
    graph(graph),
    segments((graph.index->sigma() > graph.index->firstNode() ? (graph.index->sigma() - graph.index->firstNode()) / 2 : 0))
  {
    if(use_translation)
    {
      // We assume that the translation exists if we are told to use it.
      graph.for_each_segment([&](const std::string& name, std::pair<nid_t, nid_t> nodes) -> bool
      {
        size_t relative = (gbwt::Node::encode(nodes.first, false) - graph.index->firstNode()) / 2;
        size_t length = nodes.second - nodes.first;
        for(size_t i = relative; i < relative + length; i++)
        {
          this->segments[i] = std::pair<size_t, size_t>(this->names.size(), length);
        }
        this->names.emplace_back(name);
        return true;
      });
    }
    else
    {
      graph.for_each_handle([&](const handle_t& handle)
      {
        size_t relative = (GBWTGraph::handle_to_node(handle) - graph.index->firstNode()) / 2;
        this->segments[relative] = std::pair<size_t, size_t>(this->names.size(), 1);
        this->names.emplace_back(std::to_string(graph.get_id(handle)));
      });
    }
  }

  size_t size() const { return this->names.size(); }

  std::pair<std::string_view, size_t> get(const handle_t& handle) const
  {
    return this->get(GBWTGraph::handle_to_node(handle));
  }

  std::pair<std::string_view, size_t> get(gbwt::node_type node) const
  {
    size_t relative = (node - this->graph.index->firstNode()) / 2;
    size_t offset = this->segments[relative].first;
    return std::make_pair(std::string_view(this->names[offset]), this->segments[relative].second);
  }

  const GBWTGraph& graph;

  // This vector goes over the same range as `graph.real_nodes`. The first component
  // is offset in `names` and the second is the length of the segment in nodes.
  std::vector<std::pair<size_t, size_t>> segments;
  std::vector<std::string> names;
};

//------------------------------------------------------------------------------

void
write_segments(const GBWTGraph& graph, const SegmentCache& cache, TSVWriter& writer, bool show_progress)
{
  double start = gbwt::readTimer();
  size_t segments = 0;
  if(show_progress)
  {
    std::cerr << "Writing segments" << std::endl;
  }

  std::string_view prev(nullptr, 0);
  graph.for_each_handle([&](const handle_t& handle)
  {
    auto segment = cache.get(handle);
    if(segment.first != prev)
    {
      if(!prev.empty()) { writer.newline(); }
      prev = segment.first;
      writer.put('S'); writer.newfield();
      writer.write(segment.first); writer.newfield();
      segments++;
    }
    writer.write(graph.get_sequence_view(handle));
  });
  if(!prev.empty()) { writer.newline(); }

  if(show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Wrote " << segments << " segments in " << seconds << " seconds" << std::endl;
  }
}

void
write_links(const GBWTGraph& graph, const SegmentCache& cache, std::ostream& out, const GFAExtractionParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Writing links" << std::endl;
  }

  size_t threads = parameters.threads();
  std::vector<ManualTSVWriter> writers(threads, ManualTSVWriter(out));
  std::vector<size_t> links(threads, 0);

  if(parameters.use_translation && graph.has_segment_names())
  {
    graph.for_each_link([&](const edge_t& edge, const std::string& from, const std::string& to) -> bool
    {
      size_t thread = omp_get_thread_num();
      ManualTSVWriter& writer = writers[thread];
      writer.put('L'); writer.newfield();
      writer.write(from); writer.newfield();
      writer.put((graph.get_is_reverse(edge.first) ? '-' : '+')); writer.newfield();
      writer.write(to); writer.newfield();
      writer.put((graph.get_is_reverse(edge.second) ? '-' : '+')); writer.newfield();
      writer.write("0M"); writer.newline();
      links[thread]++;
      if(writer.full())
      {
        #pragma omp critical
        {
          writer.flush();
        }
      }
      return true;
    }, (threads > 1));
  }
  else
  {
    graph.for_each_edge([&](const edge_t& edge)
    {
      size_t thread = omp_get_thread_num();
      ManualTSVWriter& writer = writers[thread];
      writer.put('L'); writer.newfield();
      writer.write(cache.get(edge.first).first); writer.newfield();
      writer.put((graph.get_is_reverse(edge.first) ? '-' : '+')); writer.newfield();
      writer.write(cache.get(edge.second).first); writer.newfield();
      writer.put((graph.get_is_reverse(edge.second) ? '-' : '+')); writer.newfield();
      writer.write("0M"); writer.newline();
      links[thread]++;
      if(writer.full())
      {
        #pragma omp critical
        {
          writer.flush();
        }
      }
    }, (threads > 1));
  }

  // Flush the writers and count the total number of links.
  size_t total_links = 0;
  for(size_t i = 0; i < threads; i++)
  {
    writers[i].flush();
    total_links += links[i];
  }

  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Wrote " << total_links << " links in " << seconds << " seconds" << std::endl;
  }
}

// Write one path in panSN P line format (including optional bracketed offset) and synthesizing phase field if empty.
// Use the given sample name instead of computing it ourselves.
void
write_pan_sn_path(const gbwt::GBWT& index, const SegmentCache& segment_cache, const LargeRecordCache& record_cache, ManualTSVWriter& writer, gbwt::size_type path_id, const std::string& sample_name)
{
  const gbwt::PathName& path_name = index.metadata.path(path_id);
  writer.put('P'); writer.newfield();
  writer.write(sample_name);
  writer.put('#');
  writer.write(path_name.phase == GBWTGraph::NO_PHASE ? PathMetadata::NO_HAPLOTYPE : path_name.phase);
  writer.put('#');
  if(index.metadata.hasContigNames()) { writer.write(index.metadata.contig(path_name.contig)); }
  else { writer.write(path_name.contig); }
  if(path_name.count != 0)
  {
    // TODO: We're going to assume we're a named path and we mean to have an
    // offset here. If we're actually a haplotype path, vg would expect a
    // not-quite-panSN '#' separator.
    writer.put('[');
    writer.write(path_name.count);
    writer.put(']');
  }
  writer.newfield();

  gbwt::vector_type path = record_cache.extract(gbwt::Path::encode(path_id, false));
  size_t offset = 0;
  while(offset < path.size())
  {
    auto segment = segment_cache.get(path[offset]);
    writer.write(segment.first);
    writer.put((gbwt::Node::is_reverse(path[offset]) ? '-' : '+'));
    offset += segment.second;
    if(offset < path.size()) { writer.put(','); }
  }

  writer.newfield();
  writer.put('*');
  writer.newline();
  #pragma omp critical
  {
    writer.flush();
  }
}

void
write_generic_paths(const GBWTGraph& graph, const SegmentCache& segment_cache, const LargeRecordCache& record_cache, std::ostream& out, gbwt::size_type ref_sample, const GFAExtractionParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Writing generic paths" << std::endl;
  }
  std::atomic<size_t> paths(0);

  const gbwt::GBWT& index = *(graph.index);

  {
    std::vector<gbwt::size_type> generic_paths = index.metadata.pathsForSample(ref_sample);
    std::vector<ManualTSVWriter> writers(parameters.threads(), ManualTSVWriter(out));

    // Some compilers default to older versions of OpenMP that do not support range-based for loops.
    #pragma omp parallel for schedule(dynamic, 1)
    for(size_t i = 0; i < generic_paths.size(); i++)
    {
      gbwt::size_type path_id = generic_paths[i];
      ManualTSVWriter& writer = writers[omp_get_thread_num()];
      const gbwt::PathName& path_name = index.metadata.path(path_id);
      gbwt::vector_type path = record_cache.extract(gbwt::Path::encode(path_id, false));
      writer.put('P'); writer.newfield();
      writer.write(index.metadata.contig(path_name.contig));
      if(path_name.count != 0)
      {
        // We have a subrange on this generic path
        writer.put('[');
        writer.write(path_name.count);
        writer.put(']');
      }

      writer.newfield();
      size_t offset = 0;
      while(offset < path.size())
      {
        auto segment = segment_cache.get(path[offset]);
        writer.write(segment.first);
        writer.put((gbwt::Node::is_reverse(path[offset]) ? '-' : '+'));
        offset += segment.second;
        if(offset < path.size()) { writer.put(','); }
      }
      writer.newfield();
      writer.put('*');
      writer.newline();
      #pragma omp critical
      {
        writer.flush();
      }
    }

    paths += generic_paths.size();
  }
  
  // We don't write reference paths as P lines, just generic paths.

  if(parameters.show_progress && paths > 0)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Wrote " << paths << " paths in " << seconds << " seconds" << std::endl;
  }
}

void
write_pan_sn(const GBWTGraph& graph, const SegmentCache& segment_cache, const LargeRecordCache& record_cache, std::ostream& out, const GFAExtractionParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Writing PanSN paths" << std::endl;
  }

  const gbwt::GBWT& index = *(graph.index);
  for(gbwt::size_type path_id = 0; path_id < index.metadata.paths(); path_id++)
  {
    const gbwt::PathName& path_name = index.metadata.path(path_id);
    if(path_name.count > 0)
    {
      std::cerr << "Warning: Fragment/count field is in use, there may be duplicate path names" << std::endl;
      break;
    }
  }
  std::vector<ManualTSVWriter> writers(parameters.threads(), ManualTSVWriter(out));

  // Some compilers default to older versions of OpenMP that do not support range-based for loops.
  #pragma omp parallel for schedule(dynamic, 1)
  for(gbwt::size_type path_id = 0; path_id < index.metadata.paths(); path_id++)
  {
    ManualTSVWriter& writer = writers[omp_get_thread_num()];
    const gbwt::PathName& path_name = index.metadata.path(path_id);
    std::string sample_name;
    if(index.metadata.hasSampleNames()) {
      sample_name = index.metadata.sample(path_name.sample);
    }
    else
    {
      sample_name = std::to_string(path_name.sample);
    }
    write_pan_sn_path(index, segment_cache, record_cache, writer, path_id, sample_name);
  }

  if(parameters.show_progress && index.metadata.paths() > 0)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Wrote " << index.metadata.paths() << " paths in " << seconds << " seconds" << std::endl;
  }
}

// Writes the given path as a GFA walk to the writer but does not flush the writer.
void
write_walk(const GBWTGraph& graph, const SegmentCache& segment_cache, const LargeRecordCache& record_cache, ManualTSVWriter& writer, gbwt::size_type path_id)
{
  const gbwt::PathName& path_name = graph.index->metadata.path(path_id);
  gbwt::vector_type path = record_cache.extract(gbwt::Path::encode(path_id, false));
  size_t length = 0;
  for(auto node : path) { length += graph.get_length(GBWTGraph::node_to_handle(node)); }
  writer.put('W'); writer.newfield();
  if(graph.index->metadata.hasSampleNames()) { writer.write(graph.index->metadata.sample(path_name.sample)); }
  else { writer.write(path_name.sample); }
  writer.newfield();
  writer.write(path_name.phase == GBWTGraph::NO_PHASE ? PathMetadata::NO_HAPLOTYPE : path_name.phase);
  writer.newfield();
  if(graph.index->metadata.hasContigNames()) { writer.write(graph.index->metadata.contig(path_name.contig)); }
  else { writer.write(path_name.contig); }
  writer.newfield();
  writer.write(path_name.count); writer.newfield();
  writer.write(path_name.count + length); writer.newfield();
  size_t offset = 0;
  while(offset < path.size())
  {
    auto segment = segment_cache.get(path[offset]);
    writer.put((gbwt::Node::is_reverse(path[offset]) ? '<' : '>'));
    writer.write(segment.first);
    offset += segment.second;
  }
  writer.newline();
}

// Write haplotype paths (including reference paths) as walks.
void
write_walks(const GBWTGraph& graph, const SegmentCache& segment_cache, const LargeRecordCache& record_cache, std::ostream& out, gbwt::size_type ref_sample, const GFAExtractionParameters& parameters)
{
  double start = gbwt::readTimer();
  std::atomic<size_t> walks(0);
  if(parameters.show_progress)
  {
    std::cerr << "Writing walks" << std::endl;
  }

  const gbwt::GBWT& index = *(graph.index);
  std::vector<ManualTSVWriter> writers(parameters.threads(), ManualTSVWriter(out));

  #pragma omp parallel for schedule(dynamic, 1)
  for(gbwt::size_type path_id = 0; path_id < index.metadata.paths(); path_id++)
  {
    const gbwt::PathName& path_name = index.metadata.path(path_id);
    if(path_name.sample == ref_sample) { continue; }
    walks++;
    write_walk(graph, segment_cache, record_cache, writers[omp_get_thread_num()], path_id);
    #pragma omp critical
    {
      writers[omp_get_thread_num()].flush();
    }
  }

  if(parameters.show_progress && walks > 0)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Wrote " << walks << " walks in " << seconds << " seconds" << std::endl;
  }
}

// Write reference paths as walks.
void
write_ref_walks(const GBWTGraph& graph, const SegmentCache& segment_cache, const LargeRecordCache& record_cache, std::ostream& out, const GFAExtractionParameters& parameters)
{
  double start = gbwt::readTimer();
  std::atomic<size_t> walks(0);
  if(parameters.show_progress)
  {
    std::cerr << "Writing reference walks" << std::endl;
  }

  // Figure out sample ids for reference paths.
  std::string ref_samples_tag = graph.index->tags.get(REFERENCE_SAMPLE_LIST_GBWT_TAG);
  sample_name_set ref_samples = parse_reference_samples_tag(ref_samples_tag);
  std::set<gbwt::size_type> ref_sample_ids;
  for(const std::string& ref_sample : ref_samples)
  {
    ref_sample_ids.insert(graph.index->metadata.sample(ref_sample));
  }

  const gbwt::GBWT& index = *(graph.index);
  std::vector<ManualTSVWriter> writers(parameters.threads(), ManualTSVWriter(out));

  #pragma omp parallel for schedule(dynamic, 1)
  for(gbwt::size_type path_id = 0; path_id < index.metadata.paths(); path_id++)
  {
    const gbwt::PathName& path_name = index.metadata.path(path_id);
    if(ref_sample_ids.find(path_name.sample) == ref_sample_ids.end()) { continue; }
    walks++;
    write_walk(graph, segment_cache, record_cache, writers[omp_get_thread_num()], path_id);
    #pragma omp critical
    {
      writers[omp_get_thread_num()].flush();
    }
  }

  if(parameters.show_progress && walks > 0)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Wrote " << walks << " walks in " << seconds << " seconds" << std::endl;
  }
}

void
write_all_paths(const GBWTGraph& graph, const SegmentCache& segment_cache, const LargeRecordCache& record_cache, std::ostream& out, const GFAExtractionParameters& parameters)
{
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Writing paths" << std::endl;
  }

  const gbwt::GBWT& index = *(graph.index);
  std::vector<ManualTSVWriter> writers(parameters.threads(), ManualTSVWriter(out));

  #pragma omp parallel for schedule(dynamic, 1)
  for(gbwt::size_type seq_id = 0; seq_id < index.sequences(); seq_id += 2)
  {
    ManualTSVWriter& writer = writers[omp_get_thread_num()];
    gbwt::size_type path_id = seq_id / 2;
    gbwt::vector_type path = record_cache.extract(seq_id);
    writer.put('P'); writer.newfield();
    writer.write(path_id); writer.newfield();
    size_t offset = 0;
    while(offset < path.size())
    {
      auto segment = segment_cache.get(path[offset]);
      writer.write(segment.first);
      writer.put((gbwt::Node::is_reverse(path[offset]) ? '-' : '+'));
      offset += segment.second;
      if(offset < path.size()) { writer.put(','); }
    }
    writer.newfield();
    writer.put('*');
    writer.newline();
    #pragma omp critical
    {
      writer.flush();
    }
  }

  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Wrote " << (index.sequences() / 2) << " paths in " << seconds << " seconds" << std::endl;
  }
}

//------------------------------------------------------------------------------

void
gbwt_to_gfa(const GBZ& gbz, std::ostream& out, const GFAExtractionParameters& parameters)
{
  const GBWTGraph& graph = gbz.graph;
  bool sufficient_metadata = graph.index->hasMetadata() && graph.index->metadata.hasPathNames();

  // Cache segment names.
  double start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Caching segments" << std::endl;
  }
  bool use_translation = parameters.use_translation & graph.has_segment_names();
  SegmentCache segment_cache(graph, use_translation);
  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Cached " << segment_cache.size() << " segments in " << seconds << " seconds" << std::endl;
  }

  // Cache large GBWT records.
  start = gbwt::readTimer();
  if(parameters.show_progress)
  {
    std::cerr << "Caching large GBWT records" << std::endl;
  }
  LargeRecordCache record_cache(*(graph.index), parameters.large_record_bytes);
  if(parameters.show_progress)
  {
    double seconds = gbwt::readTimer() - start;
    std::cerr << "Cached " << record_cache.size() << " GBWT records larger than " << parameters.large_record_bytes << " bytes in " << seconds << " seconds" << std::endl;
  }

  // Cache and write the header and the segments using a single writer.
  TSVWriter writer(out);
  writer.put('H'); writer.newfield();
  writer.write(std::string("VN:Z:1.1"));
  if(graph.index->tags.contains(REFERENCE_SAMPLE_LIST_GBWT_TAG))
  {
    // We need to save the reference sample list
    writer.newfield();
    writer.write(REFERENCE_SAMPLE_LIST_GFA_TAG);
    writer.put(':');
    writer.put('Z');
    writer.put(':');
    writer.write(graph.index->tags.get(REFERENCE_SAMPLE_LIST_GBWT_TAG));
  }
  writer.newline();
  if(!use_translation)
  {
    // If translation is in use, we may output the translation target or its subgraph.
    GraphName graph_name = gbz.graph_name();
    std::vector<std::string> header_lines = graph_name.gfa_header_lines();
    for(const std::string& line : header_lines) { writer.write(line); writer.newline(); }
  }
  write_segments(graph, segment_cache, writer, parameters.show_progress);
  writer.flush();

  // Write the links and paths using multiple threads.
  int old_threads = omp_get_max_threads();
  omp_set_num_threads(parameters.threads());
  write_links(graph, segment_cache, out, parameters);
  if(sufficient_metadata)
  {
    gbwt::size_type generic_ref_sample = graph.index->metadata.sample(GENERIC_PATH_SAMPLE_NAME);
    switch(parameters.mode)
    {
      case GFAExtractionParameters::mode_default:
        write_generic_paths(graph, segment_cache, record_cache, out, generic_ref_sample, parameters);
        write_walks(graph, segment_cache, record_cache, out, generic_ref_sample, parameters);
        break;
      case GFAExtractionParameters::mode_pan_sn:
        write_pan_sn(graph, segment_cache, record_cache, out, parameters);
        break;
      case GFAExtractionParameters::mode_ref_only:
        write_generic_paths(graph, segment_cache, record_cache, out, generic_ref_sample, parameters);
        write_ref_walks(graph, segment_cache, record_cache, out, parameters);
        break;
    }
  }
  else
  {
    std::cerr << "Warning: No metadata available, writing all paths as P-lines" << std::endl;
    write_all_paths(graph, segment_cache, record_cache, out, parameters);
  }

  // Restore the number of threads.
  omp_set_num_threads(old_threads);
}

//------------------------------------------------------------------------------

void
canonical_edges_from(const GBWTGraph& graph, handle_t from_handle, TSVWriter& writer)
{
  // Because we iterate over the right (exit side) edges of from_handle,
  // they are sorted by (to_id, to_is_reverse).
  gbwt::node_type from = GBWTGraph::handle_to_node(from_handle);
  graph.follow_edges(from_handle, false, [&](const handle_t& to_handle)
  {
    gbwt::node_type to = GBWTGraph::handle_to_node(to_handle);
    if(edge_is_canonical(from, to))
    {
      writer.put('L'); writer.newfield();
      writer.write(std::to_string(graph.get_id(from_handle))); writer.newfield();
      writer.put((gbwt::Node::is_reverse(from) ? '-' : '+')); writer.newfield();
      writer.write(std::to_string(graph.get_id(to_handle))); writer.newfield();
      writer.put((gbwt::Node::is_reverse(to) ? '-' : '+'));
      writer.newline();
    }
  });
}

void
gbwt_to_canonical_gfa(const GBWTGraph& graph, std::ostream& out)
{
  TSVWriter writer(out);

  // Cache segment names.
  SegmentCache segment_cache(graph, false);

  // Single-threaded for_each_handle visits the nodes in order.
  graph.for_each_handle([&](const handle_t& handle)
  {
    writer.put('S'); writer.newfield();
    writer.write(segment_cache.get(handle).first); writer.newfield();
    writer.write(graph.get_sequence_view(handle));
    writer.newline();

    canonical_edges_from(graph, handle, writer);
    canonical_edges_from(graph, graph.flip(handle), writer);
  });

  writer.flush();
}

//------------------------------------------------------------------------------

} // namespace gbwtgraph
