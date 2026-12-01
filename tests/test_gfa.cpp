#include <gtest/gtest.h>

#include <gbwtgraph/gbwtgraph.h>
#include <gbwtgraph/gfa.h>
#include <gbwtgraph/internal.h>

#include <handlegraph/algorithms/canonical_gfa.hpp>

#include <sstream>

#include "shared.h"

using namespace gbwtgraph;

namespace
{

//------------------------------------------------------------------------------

// We do not check GBWT metadata here, as we have separate tests (GBWTMetadata) for that.
// We also do not check node-to-segment translation in compare_graphs(), as we have a separate check for that.
class GFAConstruction : public ::testing::Test
{
public:
  gbwt::GBWT index;
  NaiveGraph source;
  GBWTGraph graph;

  GFAConstruction()
  {
  }

  void SetUp() override
  {
    this->index = build_gbwt_index();
    this->source = build_naive_graph(false);
    this->graph = GBWTGraph(this->index, this->source);
  }

  void check_paths(const GBWTGraph& gfa_graph, const GBWTGraph* truth) const
  {
    std::unordered_map<std::string, handlegraph::PathSense> truth_paths;
    truth->for_each_path_matching(nullptr, nullptr, nullptr, [&](const path_handle_t truth_path)
    {
      truth_paths[truth->get_path_name(truth_path)] = truth->get_sense(truth_path);
    });

    std::unordered_map<std::string, handlegraph::PathSense> observed_paths;
    gfa_graph.for_each_path_matching(nullptr, nullptr, nullptr, [&](const path_handle_t gfa_path)
    {
      observed_paths[gfa_graph.get_path_name(gfa_path)] = gfa_graph.get_sense(gfa_path);
    });
    
    for (auto& kv : observed_paths) {
      EXPECT_TRUE(truth_paths.count(kv.first)) << "GFA has extraneous path " << kv.first;
    }
    for (auto& kv : truth_paths) {
      ASSERT_TRUE(observed_paths.count(kv.first)) << "GFA is missing truth path " << kv.first;
      EXPECT_EQ(observed_paths[kv.first], kv.second) << "GFA has wrong sense for path " << kv.first;
    }
  }

  void check_translation(const NaiveGraph& source, const std::vector<translation_type>& truth) const
  {
    ASSERT_TRUE(source.uses_translation()) << "Segment translation not in use";
    ASSERT_GE(source.get_segment_count(), truth.size()) << "Too few segments in the translation";
    for(const translation_type& translation : truth)
    {
      EXPECT_EQ(source.translate(translation.first), translation.second) << "Invalid translation for " << translation.first;
    }
  }

  void check_no_translation(const GBWTGraph& graph) const
  {
    ASSERT_FALSE(graph.has_segment_names()) << "The graph has segment names";
    graph.for_each_handle([&](const handle_t& handle)
    {
      nid_t id = graph.get_id(handle);
      std::pair<std::string, size_t> correct(std::to_string(id), 0);
      EXPECT_EQ(graph.get_segment_name_and_offset(handle), correct) << "Invalid null translation for node " << id;
      EXPECT_EQ(graph.get_segment_name(handle), correct.first) << "Invalid null segment name for node " << id;
      EXPECT_EQ(graph.get_segment_offset(handle), correct.second) << "Invalid null segment offset for node " << id;
      handle_t reverse = graph.flip(handle);
      EXPECT_EQ(graph.get_segment_name_and_offset(reverse), correct) << "Invalid null translation for reverse node " << id;
      EXPECT_EQ(graph.get_segment_name(reverse), correct.first) << "Invalid null segment name for reverse node " << id;
      EXPECT_EQ(graph.get_segment_offset(reverse), correct.second) << "Invalid null segment offset for reverse node " << id;
      auto segment = graph.get_segment(handle);
      std::pair<nid_t, nid_t> range(id, id + 1);
      EXPECT_EQ(segment.first, correct.first) << "Invalid null segment containing node " << id;
      EXPECT_EQ(segment.second, range) << "Invalid node range for null segment containing node " << id;
    });
  }

  void check_translation(const GBWTGraph& graph, const std::vector<translation_type>& truth) const
  {
    ASSERT_TRUE(graph.has_segment_names()) << "The graph has no segment names";

    // Forward orientation.
    for(const translation_type& translation : truth)
    {
      size_t offset = 0;
      for(nid_t id = translation.second.first; id < translation.second.second; id++)
      {
        handle_t handle = graph.get_handle(id, false);
        size_t node_length = graph.get_length(handle);
        ASSERT_TRUE(node_length > 0) << "Node appears empty";

        // Check the SegmentHandleGraph API
        std::pair<std::string, size_t> correct(translation.first, offset);
        EXPECT_EQ(graph.get_segment_name_and_offset(handle), correct) << "Invalid translation for node " << id;
        EXPECT_EQ(graph.get_segment_name(handle), correct.first) << "Invalid segment name for node " << id;
        EXPECT_EQ(graph.get_segment_offset(handle), correct.second) << "Invalid segment offset for node " << id;

        // Check the NamedNodeBackTranslation API
        for (size_t start = 0; start + 1 < node_length; start++) {
          for (size_t length = 1; start + length <= node_length; length++) {
            // For each possible range on this node, make a range.
            oriented_node_range_t graph_range {id, false, start, length};
            // And translate it back to GFA coordinates
            std::vector<oriented_node_range_t> back_translated = graph.translate_back(graph_range);

            EXPECT_EQ(back_translated.size(), 1ul) << "GFA segments appear merged in graph";
            EXPECT_EQ(graph.get_back_graph_node_name(std::get<0>(back_translated[0])), translation.first) << "Graph node belongs to wrong GFA segment";
            ASSERT_FALSE(std::get<1>(back_translated[0])) << "Graph node is backward in GFA segment";
            EXPECT_EQ(std::get<2>(back_translated[0]), offset + start) << "Graph node range begins at wrong offset on GFA segment";
            EXPECT_EQ(std::get<3>(back_translated[0]), length) << "Graph node range translated to GFA range of wrong length";
          }
        }

        offset += node_length;
      }
    }

    // Reverse orientation.
    for(const translation_type& translation : truth)
    {
      size_t offset = 0;
      for(nid_t i = translation.second.second; i > translation.second.first; i--)
      {
        nid_t id = i - 1;
        handle_t handle = graph.get_handle(id, true);
        size_t node_length = graph.get_length(handle);
        ASSERT_TRUE(node_length > 0) << "Node appears empty";

        // Check the SegmentHandleGraph API
        std::pair<std::string, size_t> correct(translation.first, offset);
        EXPECT_EQ(graph.get_segment_name_and_offset(handle), correct) << "Invalid translation for reverse node " << id;
        EXPECT_EQ(graph.get_segment_name(handle), correct.first) << "Invalid segment name for reverse node " << id;
        EXPECT_EQ(graph.get_segment_offset(handle), correct.second) << "Invalid segment offset for reverse node " << id;

        // Check the NamedNodeBackTranslation API
        for (size_t start = 0; start + 1 < node_length; start++) {
          for (size_t length = 1; start + length <= node_length; length++) {
            // For each possible range on this node, make a range.
            oriented_node_range_t graph_range {id, true, start, length};
            // And translate it back to GFA coordinates
            std::vector<oriented_node_range_t> back_translated = graph.translate_back(graph_range);

            EXPECT_EQ(back_translated.size(), 1ul) << "GFA segments appear merged in graph";
            EXPECT_EQ(graph.get_back_graph_node_name(std::get<0>(back_translated[0])), translation.first) << "Graph node belongs to wrong GFA segment";
            ASSERT_TRUE(std::get<1>(back_translated[0])) << "Graph node is backward in GFA segment";
            EXPECT_EQ(std::get<2>(back_translated[0]), offset + start) << "Graph node range begins at wrong offset on GFA segment";
            EXPECT_EQ(std::get<3>(back_translated[0]), length) << "Graph node range translated to GFA range of wrong length";
          }
        }

        offset += node_length;
      }
    }

    // Entire segments.
    for(const translation_type& translation : truth)
    {
      for(nid_t id = translation.second.first; id < translation.second.second; id++)
      {
        EXPECT_EQ(graph.get_segment(graph.get_handle(id, false)), translation) << "Invalid segment for node " << id;
      }
    }

    // For each segment.
    bool ok = true;
    auto iter = truth.begin();
    graph.for_each_segment([&](const std::string& name, std::pair<nid_t, nid_t> nodes) -> bool
    {
      if(iter == truth.end() || name != iter->first || nodes != iter->second)
      {
        ok = false; return false;
      }
      ++iter;
      return true;
    });
    ASSERT_TRUE(ok) << "for_each_segment() did not find the right translations";
    EXPECT_EQ(iter, truth.end()) << "for_each_segment() did not find all translations";
  }

  void check_links(const GBWTGraph& graph, const std::vector<edge_t>& edges) const
  {
    bool ok = true;
    auto iter = edges.begin();
    graph.for_each_link([&](const edge_t& edge, const std::string& from, const std::string& to) -> bool
    {
      std::string from_segment = graph.get_segment_name(edge.first);
      std::string to_segment = graph.get_segment_name(edge.second);
      if(iter == edges.end() || edge != *iter || from != from_segment || to != to_segment)
      {
        ok = false; return false;
      }
      ++iter;
      return true;
    });
    ASSERT_TRUE(ok) << "for_each_link() did not find the right links";
    EXPECT_EQ(iter, edges.end()) << "for_each_links() did not find all links";
  }
};

TEST_F(GFAConstruction, NormalGraph)
{
  auto gfa_parse = gfa_to_gbwt("gfas/example.gfa");
  const gbwt::GBWT& index = *(gfa_parse.first);
  GBWTGraph graph(*(gfa_parse.first), *(gfa_parse.second));

  ASSERT_FALSE(gfa_parse.second->uses_translation()) << "Unnecessary segment translation";

  compare_gbwts(index, this->index, NO_FLAGS, "");
  compare_graphs(graph, this->graph, NO_FLAGS, "");
  this->check_no_translation(graph);
}

TEST_F(GFAConstruction, WithZeroSegment)
{
  auto gfa_parse = gfa_to_gbwt("gfas/example_0-based.gfa");
  const gbwt::GBWT& index = *(gfa_parse.first);
  GBWTGraph graph(*(gfa_parse.first), *(gfa_parse.second));

  std::vector<translation_type> translation =
  {
    { "0", { 1, 2 } },
    { "1", { 2, 3 } },
    { "3", { 4, 5 } },
    { "4", { 5, 6 } },
    { "5", { 6, 7 } },
    { "6", { 7, 8 } },
    { "7", { 8, 9 } },
    { "8", { 9, 10 } },
  };
  this->check_translation(*(gfa_parse.second), translation);

  compare_gbwts(index, this->index, NO_FLAGS, "");
  compare_graphs(graph, this->graph, NO_FLAGS, "");
  this->check_translation(graph, translation);

  std::vector<edge_t> links =
  {
    edge_t(graph.get_handle(1, false), graph.get_handle(2, false)),
    edge_t(graph.get_handle(1, false), graph.get_handle(4, false)),
    edge_t(graph.get_handle(2, false), graph.get_handle(4, false)),
    edge_t(graph.get_handle(4, false), graph.get_handle(5, false)),
    edge_t(graph.get_handle(5, false), graph.get_handle(6, false)),
    edge_t(graph.get_handle(6, false), graph.get_handle(7, false)),
    edge_t(graph.get_handle(6, false), graph.get_handle(8, false)),
    edge_t(graph.get_handle(7, false), graph.get_handle(9, false)),
    edge_t(graph.get_handle(8, false), graph.get_handle(9, false)),
  };
  this->check_links(graph, links);
}

TEST_F(GFAConstruction, StringSegmentNames)
{
  auto gfa_parse = gfa_to_gbwt("gfas/example_str-names.gfa");
  const gbwt::GBWT& index = *(gfa_parse.first);
  GBWTGraph graph(*(gfa_parse.first), *(gfa_parse.second));

  std::vector<translation_type> translation =
  {
    { "s1", { 1, 2 } },
    { "s2", { 2, 3 } },
    { "s4", { 4, 5 } },
    { "s5", { 5, 6 } },
    { "s6", { 6, 7 } },
    { "s7", { 7, 8 } },
    { "s8", { 8, 9 } },
    { "s9", { 9, 10 } },
  };
  this->check_translation(*(gfa_parse.second), translation);

  compare_gbwts(index, this->index, NO_FLAGS, "");
  compare_graphs(graph, this->graph, NO_FLAGS, "");
  this->check_translation(graph, translation);

  std::vector<edge_t> links =
  {
    edge_t(graph.get_handle(1, false), graph.get_handle(2, false)),
    edge_t(graph.get_handle(1, false), graph.get_handle(4, false)),
    edge_t(graph.get_handle(2, false), graph.get_handle(4, false)),
    edge_t(graph.get_handle(4, false), graph.get_handle(5, false)),
    edge_t(graph.get_handle(5, false), graph.get_handle(6, false)),
    edge_t(graph.get_handle(6, false), graph.get_handle(7, false)),
    edge_t(graph.get_handle(6, false), graph.get_handle(8, false)),
    edge_t(graph.get_handle(7, false), graph.get_handle(9, false)),
    edge_t(graph.get_handle(8, false), graph.get_handle(9, false)),
  };
  this->check_links(graph, links);
}

TEST_F(GFAConstruction, SegmentChopping)
{
  GFAParsingParameters parameters;
  parameters.max_node_length = 3;
  auto gfa_parse = gfa_to_gbwt("gfas/example_chopping.gfa", parameters);
  const gbwt::GBWT& index = *(gfa_parse.first);
  GBWTGraph graph(*(gfa_parse.first), *(gfa_parse.second));

  std::vector<translation_type> translation =
  {
    { "1", { 1, 2 } },
    { "2", { 2, 3 } },
    { "4", { 4, 6 } },
    { "6", { 6, 7 } },
    { "7", { 7, 8 } },
    { "8", { 8, 9 } },
    { "9", { 9, 10 } },
  };
  this->check_translation(*(gfa_parse.second), translation);

  compare_gbwts(index, this->index, NO_FLAGS, "");
  compare_graphs(graph, this->graph, NO_FLAGS, "");
  this->check_translation(graph, translation);

  std::vector<edge_t> links =
  {
    edge_t(graph.get_handle(1, false), graph.get_handle(2, false)),
    edge_t(graph.get_handle(1, false), graph.get_handle(4, false)),
    edge_t(graph.get_handle(2, false), graph.get_handle(4, false)),
    edge_t(graph.get_handle(5, false), graph.get_handle(6, false)),
    edge_t(graph.get_handle(6, false), graph.get_handle(7, false)),
    edge_t(graph.get_handle(6, false), graph.get_handle(8, false)),
    edge_t(graph.get_handle(7, false), graph.get_handle(9, false)),
    edge_t(graph.get_handle(8, false), graph.get_handle(9, false)),
  };
  this->check_links(graph, links);
}

class GFAConstructionReversal : public GFAConstruction
{
public:

  void SetUp() override
  {
    // We need to parse the P line in our truth GFA as a haplotype, so we can
    // match the W line in the test GFA.
    GFAParsingParameters parameters;
    parameters.path_name_formats.clear();
    parameters.path_name_formats.emplace_back(
      GFAParsingParameters::PAN_SN_REGEX,
      GFAParsingParameters::PAN_SN_FIELDS,
      GFAParsingParameters::PAN_SN_SENSE
    );
    auto truth = gfa_to_gbwt("gfas/reversal.gfa", parameters);
    this->index = *truth.first;
    this->source = *truth.second;
    this->graph = GBWTGraph(this->index, this->source);
  }
};

TEST_F(GFAConstructionReversal, ChoppingWithReversal)
{
  GFAParsingParameters parameters;
  parameters.max_node_length = 3;
  auto gfa_parse = gfa_to_gbwt("gfas/reversal_chopping.gfa", parameters);
  const gbwt::GBWT& index = *(gfa_parse.first);
  GBWTGraph graph(*(gfa_parse.first), *(gfa_parse.second));

  std::vector<translation_type> translation =
  {
    { "1", { 1, 2 } },
    { "2", { 2, 3 } },
    { "3", { 3, 4 } },
    { "4", { 4, 6 } },
  };
  this->check_translation(*(gfa_parse.second), translation);

  compare_gbwts(index, this->index, NO_FLAGS, "");
  compare_graphs(graph, this->graph, NO_FLAGS, "");
  this->check_translation(graph, translation);

  std::vector<edge_t> links =
  {
    edge_t(graph.get_handle(1, false), graph.get_handle(2, false)),
    edge_t(graph.get_handle(1, false), graph.get_handle(3, false)),
    edge_t(graph.get_handle(2, false), graph.get_handle(5, true)),
    edge_t(graph.get_handle(3, false), graph.get_handle(4, false)),
  };
  this->check_links(graph, links);
}

TEST_F(GFAConstructionReversal, WalksWithReversal)
{
  auto gfa_parse = gfa_to_gbwt("gfas/reversal_walks.gfa");
  const gbwt::GBWT& index = *(gfa_parse.first);
  GBWTGraph graph(*(gfa_parse.first), *(gfa_parse.second));

  ASSERT_FALSE(gfa_parse.second->uses_translation()) << "Unnecessary segment translation";

  compare_gbwts(index, this->index, NO_FLAGS, "");
  compare_graphs(graph, this->graph, NO_FLAGS, "");
  this->check_paths(graph, &(this->graph));
  this->check_no_translation(graph);
}

class GFAConstructionWalks : public GFAConstruction
{
public:
  void SetUp() override
  {
    this->index = build_gbwt_example_walks();
    this->source = build_naive_graph(false);
    this->graph = GBWTGraph(this->index, this->source);
  }
};

TEST_F(GFAConstructionWalks, WalksAndPaths)
{
  auto gfa_parse = gfa_to_gbwt("gfas/example_walks.gfa");
  const gbwt::GBWT& index = *(gfa_parse.first);
  GBWTGraph graph(*(gfa_parse.first), *(gfa_parse.second));

  ASSERT_FALSE(gfa_parse.second->uses_translation()) << "Unnecessary segment translation";

  compare_gbwts(index, this->index, NO_FLAGS, "");
  compare_graphs(graph, this->graph, NO_FLAGS, "");
  this->check_paths(graph, &(this->graph));
  this->check_no_translation(graph);
}

TEST_F(GFAConstructionWalks, WalksOnly)
{
  auto gfa_parse = gfa_to_gbwt("gfas/example_walks-only.gfa");
  const gbwt::GBWT& index = *(gfa_parse.first);
  GBWTGraph graph(*(gfa_parse.first), *(gfa_parse.second));

  ASSERT_FALSE(gfa_parse.second->uses_translation()) << "Unnecessary segment translation";

  compare_gbwts(index, this->index, NO_FLAGS, "");
  compare_graphs(graph, this->graph, NO_FLAGS, "");
  this->check_paths(graph, &(this->graph));
  this->check_no_translation(graph);
}

class GFAConstructionReference : public GFAConstruction
{
public:
  void SetUp() override
  {
    this->index = build_gbwt_example_reference();
    this->source = build_naive_graph(false);
    this->graph = GBWTGraph(this->index, this->source);
  }
};

TEST_F(GFAConstructionReference, ReferencePaths)
{
  GFAParsingParameters parameters;
  // Parse panSN paths if possible.
  parameters.path_name_formats.emplace_front(GFAParsingParameters::PAN_SN_REGEX, GFAParsingParameters::PAN_SN_FIELDS, GFAParsingParameters::PAN_SN_SENSE);
  auto gfa_parse = gfa_to_gbwt("gfas/example_reference.gfa", parameters);
  const gbwt::GBWT& index = *(gfa_parse.first);
  GBWTGraph graph(*(gfa_parse.first), *(gfa_parse.second));

  ASSERT_FALSE(gfa_parse.second->uses_translation()) << "Unnecessary segment translation";

  compare_gbwts(index, this->index, NO_FLAGS, "");
  compare_graphs(graph, this->graph, NO_FLAGS, "");
  this->check_paths(graph, &(this->graph));
  this->check_no_translation(graph);
}

//------------------------------------------------------------------------------

// `redundant.gfa` and `dedup.gfa` (with sequences in `dedup.fa`) describe the
// same graph. The former stores all node sequences directly, which leads to a
// linearized sequence representation. The latter stores some node sequences as
// substrings of deduplicated superstrings, which leads to a non-linear
// representation of the same sequences.
class GFAConstructionDedup : public ::testing::Test
{
public:
  const std::string REDUNDANT_GFA = "gfas/redundant.gfa";
  const std::string DEDUP_GFA = "gfas/dedup.gfa";
  const std::string DEDUP_FASTA = "gfas/dedup.fa";

  std::unique_ptr<GBZ> build_gbz(const std::string& gfa_file, const std::string& fasta_file) const
  {
    GFAParsingParameters parameters;
    parameters.fasta_file = fasta_file;
    auto gfa_parse = gfa_to_gbwt(gfa_file, parameters);
    return std::make_unique<GBZ>(gfa_parse.first, gfa_parse.second);
  }

  void check_tags(const GBZ& gbz, const GBZ& truth) const
  {
    bool same_tags = (gbz.tags == truth.tags);
    ASSERT_TRUE(same_tags) << "Wrong GBZ tags";
  }
};

TEST_F(GFAConstructionDedup, RedundantSequences)
{
  std::unique_ptr<GBZ> gbz = this->build_gbz(REDUNDANT_GFA, "");
  ASSERT_TRUE(gbz->graph.linear_sequences()) << "Sequences from a GFA without external sequences are not linearized";
  gbz->graph.sanity_checks();

  // Linearizing an already linearized graph should not change anything.
  std::unique_ptr<GBZ> copy = this->build_gbz(REDUNDANT_GFA, "");
  copy->graph.linearize_sequences();
  ASSERT_TRUE(copy->graph.linear_sequences()) << "Sequences are not linearized after linearization";
  compare_gbzs(*copy, *gbz, DEFAULT_FLAGS, "linearized copy");
}

TEST_F(GFAConstructionDedup, DeduplicatedSequences)
{
  std::unique_ptr<GBZ> truth = this->build_gbz(REDUNDANT_GFA, "");
  std::unique_ptr<GBZ> gbz = this->build_gbz(DEDUP_GFA, DEDUP_FASTA);
  ASSERT_FALSE(gbz->graph.linear_sequences()) << "Sequences from a GFA with external sequences are linearized";
  gbz->graph.sanity_checks();

  // Same graph, but a different sequence representation.
  std::uint64_t flags = DEFAULT_FLAGS & ~FLAG_SEQUENCE_REPRESENTATION;
  compare_gbzs(*gbz, *truth, flags, "deduplicated copy");
  ASSERT_FALSE(gbz->graph.sequences.identical(truth->graph.sequences)) << "Deduplicated sequences have a linearized representation";
  ASSERT_LT(gbz->graph.sequences.data.size(), truth->graph.sequences.data.size()) << "Deduplicated sequences do not save space";
}

TEST_F(GFAConstructionDedup, LinearizedSequences)
{
  std::unique_ptr<GBZ> truth = this->build_gbz(REDUNDANT_GFA, "");
  std::unique_ptr<GBZ> gbz = this->build_gbz(DEDUP_GFA, DEDUP_FASTA);
  gbz->graph.linearize_sequences();
  ASSERT_TRUE(gbz->graph.linear_sequences()) << "Sequences are not linearized after linearization";
  gbz->graph.sanity_checks();

  // After linearization, the representations should be identical.
  compare_gbzs(*gbz, *truth, DEFAULT_FLAGS, "");
}

TEST_F(GFAConstructionDedup, MissingFasta)
{
  GFAParsingParameters parameters;
  EXPECT_THROW(gfa_to_gbwt(DEDUP_GFA, parameters), std::runtime_error) << "No exception without a FASTA file";
}

TEST_F(GFAConstructionDedup, Serialization)
{
  std::unique_ptr<GBZ> linearized = this->build_gbz(REDUNDANT_GFA, "");
  std::unique_ptr<GBZ> deduplicated = this->build_gbz(DEDUP_GFA, DEDUP_FASTA);

  // Serializing in older versions linearizes the sequences.
  for(std::uint32_t version = GBZ::Header::MIN_SERIALIZE_VERSION; version < GBZ::Header::DEDUP_SEQUENCES_VERSION; version++)
  {
    std::stringstream ss;
    deduplicated->simple_sds_serialize_version(ss, version);
    GBZ copy;
    copy.simple_sds_load(ss);
    std::string test_case = "linearized version " + std::to_string(version);
    compare_gbzs(copy, *linearized, DEFAULT_FLAGS, test_case);
  }

  // Newer versions should preserve the representation intact.
  for(std::uint32_t version = GBZ::Header::DEDUP_SEQUENCES_VERSION; version <= GBZ::Header::VERSION; version++)
  {
    std::stringstream ss;
    deduplicated->simple_sds_serialize_version(ss, version);
    GBZ copy;
    copy.simple_sds_load(ss);
    std::string test_case = "deduplicated version " + std::to_string(version);
    compare_gbzs(copy, *deduplicated, DEFAULT_FLAGS, test_case);
  }
}

//------------------------------------------------------------------------------

class GBWTSubgraph : public ::testing::Test
{
public:
  gbwt::GBWT select_paths(const gbwt::GBWT& source, gbwt::size_type skip) const
  {
    gbwt::GBWTBuilder builder(sdsl::bits::length(source.sigma() - 1), source.size());
    MetadataBuilder metadata_builder;
    for(gbwt::size_type path_id = 0; path_id < source.metadata.paths(); path_id += 1 + skip)
    {
      gbwt::vector_type path = source.extract(gbwt::Path::encode(path_id, false));
      builder.insert(path, true);
      gbwt::FullPathName path_name = source.metadata.fullPath(path_id);
      metadata_builder.add_gbwt_path(path_name);
    }
    builder.finish();
    builder.index.addMetadata();
    builder.index.metadata = metadata_builder.get_metadata();
    return builder.index;
  }

  void check_subgraph(const GBWTGraph& graph, const GBWTGraph& subgraph, size_t expected_ref_sample_count) const
  {
    bool nodes_ok = true;
    bool sequences_ok = true;
    bool reverse_complements_ok = true;
    subgraph.for_each_handle([&](const handle_t& handle)
    {
      if(!(graph.has_node(subgraph.get_id(handle)))) { nodes_ok = false; return; }
      if(subgraph.get_sequence(handle) != graph.get_sequence(handle)) { sequences_ok = false; }
      handle_t flipped = subgraph.flip(handle);
      if(subgraph.get_sequence(flipped) != graph.get_sequence(flipped)) { reverse_complements_ok = false; }
    });
    ASSERT_TRUE(nodes_ok) << "Some nodes were missing from the supergraph";
    ASSERT_TRUE(sequences_ok) << "Some sequences were not identical";
    ASSERT_TRUE(reverse_complements_ok) << "Some reverse complement sequences were not identical";

    bool edges_ok = true;
    subgraph.for_each_edge([&](const edge_t& edge)
    {
      if(!(graph.has_edge(edge.first, edge.second))) { edges_ok = false; }
    });
    ASSERT_TRUE(edges_ok) << "Some edges were missing from the supergraph";

    auto parent_ref_samples = parse_reference_samples_tag(*(graph.index));
    auto expected_ref_samples = present_sample_names(parent_ref_samples, *(subgraph.index));
    auto found_ref_samples = parse_reference_samples_tag(*(subgraph.index));
    ASSERT_EQ(found_ref_samples.size(), expected_ref_sample_count) << "Wrong number of reference samples in the subgraph";
    ASSERT_EQ(found_ref_samples, expected_ref_samples) << "Wrong reference samples in the subgraph";
  }
};

TEST_F(GBWTSubgraph, WithoutTranslation)
{
  auto gfa_parse = gfa_to_gbwt("gfas/for_subgraph.gfa");
  GBZ gbz(gfa_parse.first, gfa_parse.second);
  gbwt::GBWT selected = this->select_paths(gbz.index, 1);
  GBZ subgraph(std::move(selected), gbz);

  ASSERT_NO_THROW(subgraph.graph.sanity_checks()) << "The subgraph failed sanity checks";
  this->check_subgraph(gbz.graph, subgraph.graph, 0);
  EXPECT_FALSE(subgraph.graph.has_segment_names()) << "The subgraph has segment names";
}

TEST_F(GBWTSubgraph, WithTranslation)
{
  GFAParsingParameters parameters;
  parameters.max_node_length = 3;
  auto gfa_parse = gfa_to_gbwt("gfas/for_subgraph.gfa", parameters);
  GBZ gbz(gfa_parse.first, gfa_parse.second);
  gbwt::GBWT selected = this->select_paths(gbz.index, 1);
  GBZ subgraph(std::move(selected), gbz);

  ASSERT_NO_THROW(subgraph.graph.sanity_checks()) << "The subgraph failed sanity checks";
  this->check_subgraph(gbz.graph, subgraph.graph, 0);
  EXPECT_FALSE(subgraph.graph.has_segment_names()) << "The subgraph has segment names";
}

TEST_F(GBWTSubgraph, AllPaths)
{
  auto gfa_parse = gfa_to_gbwt("gfas/for_subgraph.gfa");
  GBZ gbz(gfa_parse.first, gfa_parse.second);
  gbwt::GBWT selected = this->select_paths(gbz.index, 0);
  GBZ subgraph(std::move(selected), gbz);

  ASSERT_NO_THROW(subgraph.graph.sanity_checks()) << "The subgraph failed sanity checks";
  this->check_subgraph(gbz.graph, subgraph.graph, 1);
  EXPECT_FALSE(subgraph.graph.has_segment_names()) << "The subgraph has segment names";
}

//------------------------------------------------------------------------------

// GFA -> GBZ -> GFA, including GBZ construction in more complex situations.
class GFAExtraction : public ::testing::Test
{
public:
  void extract_gfa(const GBZ& gbz, const std::string& filename, const GFAExtractionParameters& parameters) const
  {
    std::ofstream out(filename, std::ios_base::binary);
    gbwt_to_gfa(gbz, out, parameters);
    out.close();
  }

  // If a header override is given, replace the header lines related to GraphName
  // with ones derived from it.
  void compare_gfas
  (
    const std::string& test_file, const std::string& truth_file, const std::string& name, const GraphName* header_override = nullptr
  ) const
  {
    std::vector<std::string> test_rows, truth_rows;
    gbwt::readRows(test_file, test_rows, false);
    gbwt::readRows(truth_file, truth_rows, false);

    if(header_override != nullptr)
    {
      std::vector<std::string> modified_truth;
      // Keep the file header and assume that other header lines are from GraphName.
      modified_truth.push_back(truth_rows[0]);
      std::vector<std::string> header_lines = header_override->gfa_header_lines();
      modified_truth.insert(modified_truth.end(), header_lines.begin(), header_lines.end());
      // Copy all non-header lines from the truth GFA.
      for(size_t i = 1; i < truth_rows.size(); i++)
      {
        if(truth_rows[i].empty() || truth_rows[i][0] != 'H')
        {
          modified_truth.push_back(truth_rows[i]);
        }
      }
      truth_rows = std::move(modified_truth);
    }

    ASSERT_EQ(test_rows.size(), truth_rows.size()) << name << ": Invalid number of rows";
    size_t line = 0;
    for(auto iter = test_rows.begin(), truth = truth_rows.begin(); iter != test_rows.end(); ++iter, ++truth)
    {
      EXPECT_EQ(*iter, *truth) << name << ": Invalid line " << line;
      line++;
    }
  }
};

TEST_F(GFAExtraction, Components)
{
  std::string input = "gfas/components_walks.gfa";
  auto gfa_parse = gfa_to_gbwt(input);
  GBZ gbz(gfa_parse.first, gfa_parse.second);

  std::string output = gbwt::TempFile::getName("gfa-extraction");
  GFAExtractionParameters parameters;
  this->extract_gfa(gbz, output, parameters);

  this->compare_gfas(output, input, "Components");
  gbwt::TempFile::remove(output);
}

TEST_F(GFAExtraction, PathsAndWalks)
{
  std::string input = "gfas/example_walks.gfa";
  auto gfa_parse = gfa_to_gbwt(input);
  GBZ gbz(gfa_parse.first, gfa_parse.second);

  std::string output = gbwt::TempFile::getName("gfa-extraction");
  GFAExtractionParameters parameters;
  this->extract_gfa(gbz, output, parameters);

  this->compare_gfas(output, input, "Paths and walks");
  gbwt::TempFile::remove(output);
}

TEST_F(GFAExtraction, CacheRecords)
{
  std::string input = "gfas/components_walks.gfa";
  auto gfa_parse = gfa_to_gbwt(input);
  GBZ gbz(gfa_parse.first, gfa_parse.second);

  std::vector<size_t> cache_limits = { 0, 1, 2, 4, 8, 16 };
  for(size_t limit : cache_limits)
  {
    std::string output = gbwt::TempFile::getName("gfa-extraction");
    GFAExtractionParameters parameters;
    parameters.large_record_bytes = limit;
    this->extract_gfa(gbz, output, parameters);
    std::string name = "Cache records " + std::to_string(limit);
    this->compare_gfas(output, input, name);
    gbwt::TempFile::remove(output);
  }
}

TEST_F(GFAExtraction, Compressed)
{
  std::string input = "gfas/components_walks_compressed.gfa";
  auto gfa_parse = gfa_to_gbwt(input);
  GBZ gbz(gfa_parse.first, gfa_parse.second);

  std::string output = gbwt::TempFile::getName("gfa-extraction");
  GFAExtractionParameters parameters;
  this->extract_gfa(gbz, output, parameters);

  std::string truth = "gfas/components_walks.gfa";
  this->compare_gfas(output, truth, "Compressed");
  gbwt::TempFile::remove(output);
}

TEST_F(GFAExtraction, PathModes)
{
  std::string input = "gfas/default.gfa";
  auto gfa_parse = gfa_to_gbwt(input);
  GBZ gbz(gfa_parse.first, gfa_parse.second);

  // Default mode.
  {
    std::string truth = "gfas/default.gfa";
    std::string output = gbwt::TempFile::getName("gfa-modes");
    GFAExtractionParameters parameters; parameters.mode = GFAExtractionParameters::mode_default;
    this->extract_gfa(gbz, output, parameters);
    this->compare_gfas(output, truth, "Default");
    gbwt::TempFile::remove(output);
  }

  // PanSN mode.
  {
    std::string truth = "gfas/pan-sn.gfa";
    std::string output = gbwt::TempFile::getName("gfa-modes");
    GFAExtractionParameters parameters; parameters.mode = GFAExtractionParameters::mode_pan_sn;
    this->extract_gfa(gbz, output, parameters);
    this->compare_gfas(output, truth, "PanSN");
    gbwt::TempFile::remove(output);
  }

  // Reference-only mode with generic paths.
  {
    std::string truth = "gfas/generic-only.gfa";
    std::string output = gbwt::TempFile::getName("gfa-modes");
    GFAExtractionParameters parameters; parameters.mode = GFAExtractionParameters::mode_ref_only;
    this->extract_gfa(gbz, output, parameters);
    this->compare_gfas(output, truth, "Ref-only with P-lines");
    gbwt::TempFile::remove(output);
  }

  // Reference-only mode with reference paths.
  // components_ref is the same as default, but with the reference as W-lines.
  // TODO: Maybe that graph should be the default.
  {
    auto gfa_parse = gfa_to_gbwt("gfas/components_ref.gfa");
    GBZ gbz(gfa_parse.first, gfa_parse.second);
    std::string truth = "gfas/ref-only.gfa";
    std::string output = gbwt::TempFile::getName("gfa-modes");
    GFAExtractionParameters parameters; parameters.mode = GFAExtractionParameters::mode_ref_only;
    this->extract_gfa(gbz, output, parameters);
    this->compare_gfas(output, truth, "Ref-only with W-lines");
    gbwt::TempFile::remove(output);
  }
}

TEST_F(GFAExtraction, Translation)
{
  GFAParsingParameters parameters; parameters.max_node_length = 3;
  std::string input = "gfas/example_chopping.gfa";
  auto gfa_parse = gfa_to_gbwt(input, parameters);
  GBZ gbz(gfa_parse.first, gfa_parse.second);
  EXPECT_FALSE(gbz.translation_target().empty()) << "Translation target tag was not set";

  // Use translation. Here we do not know if we produced the translation target or
  // its subgraph, and hence the resulting graph will be unnamed.
  {
    std::string truth = "gfas/example_from_chopping.gfa";
    std::string output = gbwt::TempFile::getName("gfa-translation");
    GFAExtractionParameters parameters; parameters.use_translation = true;
    this->extract_gfa(gbz, output, parameters);
    GraphName empty;
    this->compare_gfas(output, truth, "With translation", &empty);
    gbwt::TempFile::remove(output);
  }

  // No translation.
  {
    std::string truth = "gfas/example_chopped.gfa";
    std::string output = gbwt::TempFile::getName("gfa-translation");
    GFAExtractionParameters parameters; parameters.use_translation = false;
    this->extract_gfa(gbz, output, parameters);
    GraphName name = gbz.graph_name();
    this->compare_gfas(output, truth, "Without translation", &name);
    gbwt::TempFile::remove(output);
  }
}

TEST_F(GFAExtraction, CanonicalGFA)
{
  std::vector<std::string> inputs = { "gfas/components_walks.gfa", "gfas/example_walks.gfa", "gfas/example_chopping.gfa" };

  for(const std::string& input : inputs)
  {
    auto gfa_parse = gfa_to_gbwt(input);
    GBZ gbz(gfa_parse.first, gfa_parse.second);

    std::stringstream truth_stream;
    handlegraph::algorithms::canonical_gfa(gbz.graph, truth_stream, true);
    std::string truth = truth_stream.str();

    std::stringstream output_stream;
    gbwt_to_canonical_gfa(gbz.graph, output_stream);
    std::string output = output_stream.str();

    ASSERT_EQ(output, truth) << "Canonical GFA mismatch for " << input;
  }
}

//------------------------------------------------------------------------------

class GBWTMetadata : public ::testing::Test
{
public:
  std::string path_name_regex;
  std::string samples_and_haplotypes;
  std::string contigs_and_fragments;

  std::vector<std::string> names;
  std::vector<gbwt::PathName::path_name_type> ids;

  GBWTMetadata()
  {
  }

  void SetUp() override
  {
    this->path_name_regex = "(.)(.)";
    this->samples_and_haplotypes = "-SH";
    this->contigs_and_fragments = "-CF";
    this->names = { "A", "B" };
    this->ids =
    {
      static_cast<gbwt::PathName::path_name_type>(1),
      static_cast<gbwt::PathName::path_name_type>(2)
    };
  }

  void check_metadata(const gbwt::Metadata& metadata, const gbwt::Metadata& expected)
  {
    // Samples.
    ASSERT_EQ(metadata.samples(), expected.samples()) << "Wrong number of samples";
    if(expected.hasSampleNames())
    {
      ASSERT_TRUE(metadata.hasSampleNames()) << "No sample names";
      bool names_ok = true;
      for(gbwt::size_type i = 0; i < metadata.samples(); i++)
      {
        if(metadata.sample(i) != expected.sample(i)) { names_ok = false; }
      }
      EXPECT_TRUE(names_ok) << "Invalid sample names";
    }
    else
    {
      EXPECT_FALSE(metadata.hasSampleNames()) << "Sample names were created";
    }

    // Haplotypes.
    EXPECT_EQ(metadata.haplotypes(), expected.haplotypes()) << "Wrong number of haplotypes";

    // Contigs.
    ASSERT_EQ(metadata.contigs(), expected.contigs()) << "Wrong number of contigs";
    if(expected.hasContigNames())
    {
      ASSERT_TRUE(metadata.hasContigNames()) << "No contig names";
      bool names_ok = true;
      for(gbwt::size_type i = 0; i < metadata.contigs(); i++)
      {
        if(metadata.contig(i) != expected.contig(i)) { names_ok = false; }
      }
      EXPECT_TRUE(names_ok) << "Invalid contig names";
    }
    else
    {
      EXPECT_FALSE(metadata.hasContigNames()) << "Contig names were created";
    }

    // Paths.
    ASSERT_EQ(metadata.paths(), expected.paths()) << "Wrong number of paths";
    if(expected.hasPathNames())
    {
      ASSERT_TRUE(metadata.hasPathNames()) << "No path names";
      bool names_ok = true;
      for(gbwt::size_type i = 0; i < metadata.paths(); i++)
      {
        if(metadata.path(i) != expected.path(i)) { names_ok = false; }
      }
      EXPECT_TRUE(names_ok) << "Invalid path names";
    }
    else
    {
      EXPECT_FALSE(metadata.hasPathNames()) << "Path names were created";
    }
  }
};

TEST_F(GBWTMetadata, SamplesAndHaplotypes)
{
  GFAParsingParameters parameters;
  parameters.path_name_formats.clear();
  parameters.path_name_formats.emplace_back(this->path_name_regex, this->samples_and_haplotypes, PathSense::HAPLOTYPE);
  auto gfa_parse = gfa_to_gbwt("gfas/components.gfa", parameters);
  const gbwt::GBWT& index = *(gfa_parse.first);

  gbwt::Metadata expected_metadata;
  expected_metadata.setSamples(this->names);
  expected_metadata.setHaplotypes(4);
  expected_metadata.setContigs(1);
  expected_metadata.addPath(0, 0, 1, 0);
  expected_metadata.addPath(0, 0, 2, 0);
  expected_metadata.addPath(1, 0, 1, 0);
  expected_metadata.addPath(1, 0, 2, 0);

  ASSERT_TRUE(index.hasMetadata()) << "No GBWT metadata was created";
  this->check_metadata(index.metadata, expected_metadata);
}

TEST_F(GBWTMetadata, ContigsAndFragments)
{
  GFAParsingParameters parameters;
  parameters.path_name_formats.clear();
  parameters.path_name_formats.emplace_back(this->path_name_regex, this->contigs_and_fragments, PathSense::HAPLOTYPE);
  auto gfa_parse = gfa_to_gbwt("gfas/components.gfa", parameters);
  const gbwt::GBWT& index = *(gfa_parse.first);

  gbwt::Metadata expected_metadata;
  expected_metadata.setSamples(1);
  expected_metadata.setHaplotypes(1);
  expected_metadata.setContigs(this->names);
  expected_metadata.addPath(0, 0, GBWTGraph::NO_PHASE, 1);
  expected_metadata.addPath(0, 0, GBWTGraph::NO_PHASE, 2);
  expected_metadata.addPath(0, 1, GBWTGraph::NO_PHASE, 1);
  expected_metadata.addPath(0, 1, GBWTGraph::NO_PHASE, 2);

  ASSERT_TRUE(index.hasMetadata()) << "No GBWT metadata was created";
  this->check_metadata(index.metadata, expected_metadata);
}

TEST_F(GBWTMetadata, Walks)
{
  auto gfa_parse = gfa_to_gbwt("gfas/components_walks.gfa");
  const gbwt::GBWT& index = *(gfa_parse.first);

  gbwt::Metadata expected_metadata;
  std::vector<std::string> samples = { "sample" };
  expected_metadata.setSamples(samples);
  expected_metadata.setHaplotypes(2);
  expected_metadata.setContigs(this->names);
  expected_metadata.addPath(0, 0, 1, 0);
  expected_metadata.addPath(0, 0, 2, 0);
  expected_metadata.addPath(0, 1, 1, 0);
  expected_metadata.addPath(0, 1, 2, 0);

  ASSERT_TRUE(index.hasMetadata()) << "No GBWT metadata was created";
  this->check_metadata(index.metadata, expected_metadata);
}

TEST_F(GBWTMetadata, WalksNoInterval)
{
  auto gfa_parse = gfa_to_gbwt("gfas/components_walks_no_interval.gfa");
  const gbwt::GBWT& index = *(gfa_parse.first);

  gbwt::Metadata expected_metadata;
  std::vector<std::string> samples = { "sample" };
  expected_metadata.setSamples(samples);
  expected_metadata.setHaplotypes(2);
  expected_metadata.setContigs(this->names);
  expected_metadata.addPath(0, 0, 1, 0);
  expected_metadata.addPath(0, 0, 2, 0);
  expected_metadata.addPath(0, 1, 1, 0);
  expected_metadata.addPath(0, 1, 2, 0);

  ASSERT_TRUE(index.hasMetadata()) << "No GBWT metadata was created";
  this->check_metadata(index.metadata, expected_metadata);
}

TEST_F(GBWTMetadata, WalksAndPaths)
{
  auto gfa_parse = gfa_to_gbwt("gfas/example_walks.gfa");
  const gbwt::GBWT& index = *(gfa_parse.first);

  gbwt::Metadata expected_metadata;
  std::vector<std::string> samples = { GENERIC_PATH_SAMPLE_NAME, "short", "alt" };
  expected_metadata.setSamples(samples);
  expected_metadata.setHaplotypes(4);
  std::vector<std::string> contigs = { "short", "alt1", "alt2", "chr" };
  expected_metadata.setContigs(contigs);
  expected_metadata.addPath(0, 0, GBWTGraph::NO_PHASE, 0);
  expected_metadata.addPath(0, 1, GBWTGraph::NO_PHASE, 0);
  expected_metadata.addPath(0, 2, GBWTGraph::NO_PHASE, 0);
  expected_metadata.addPath(1, 3, 1, 0);
  expected_metadata.addPath(2, 3, 0, 0);
  expected_metadata.addPath(1, 3, 2, 0);

  ASSERT_TRUE(index.hasMetadata()) << "No GBWT metadata was created";
  this->check_metadata(index.metadata, expected_metadata);
}

//------------------------------------------------------------------------------

class GFAGrammarTest : public ::testing::Test
{
public:
  using expansion_t = GFAGrammar::expansion_type;

  expansion_t reverse(const expansion_t& path) const
  {
    std::vector<std::pair<std::string, bool>> rev_path;
    for(auto iter = path.rbegin(); iter != path.rend(); ++iter)
    {
      rev_path.emplace_back(iter->first, !iter->second);
    }
    return rev_path;
  }

  expansion_t collect(GFAGrammarIterator& iter) const
  {
    expansion_t result;
    for(std::pair<std::string_view, bool> next = iter.next(); !next.first.empty(); next = iter.next())
    {
      result.emplace_back(std::string(next.first), next.second);
    }
    return result;
  }
};

TEST_F(GFAGrammarTest, Empty)
{
  GFAGrammar grammar;
  EXPECT_TRUE(grammar.empty()) << "New grammar is not empty";
  EXPECT_EQ(grammar.size(), size_t(0)) << "New grammar has non-zero size";
  EXPECT_EQ(grammar.expand("example"), grammar.no_rule()) << "New grammar has rules";
  GFAGrammarIterator iter = grammar.iter("example", false);
  EXPECT_EQ(iter.next(), std::make_pair(std::string_view(), false)) << "Iterator returned a value for empty grammar";

  NaiveGraph source;
  EXPECT_NO_THROW(grammar.validate(source)) << "Empty grammar failed validation";
}

TEST_F(GFAGrammarTest, NonEmpty)
{
  GFAGrammar grammar;
  std::unordered_map<std::string, expansion_t> rules
  {
    { "A", { { "1", false }, { "2", false }, { "3", false } } }, // >1>2>3
    { "B", { { "4", false }, { "5", true } } },                  // >4<5
    { "C", { { "6", true }, { "7", true }, { "8", false } } },   // <6<7>8
    { "D", { { "A", false }, { "B", true } } },                  // >A<B
    { "E", { { "B", false }, { "C", false } } },                 // >B>C
    { "F", { { "D", false }, { "E", false } } },                 // >D>E
  };
  std::unordered_map<std::string, expansion_t> expansions;
  expansions["A"] = rules["A"];
  expansions["B"] = rules["B"];
  expansions["C"] = rules["C"];
  {
    auto d = expansions["A"];
    auto b_rev = this->reverse(expansions["B"]);
    d.insert(d.end(), b_rev.begin(), b_rev.end());
    expansions["D"] = d;
  }
  {
    auto e = expansions["B"];
    auto c = expansions["C"];
    e.insert(e.end(), c.begin(), c.end());
    expansions["E"] = e;
  }
  {
    auto f = expansions["D"];
    auto e = expansions["E"];
    f.insert(f.end(), e.begin(), e.end());
    expansions["F"] = f;
  }

  // Insert the rules.
  for(auto iter = rules.begin(); iter != rules.end(); ++iter)
  {
    bool success = grammar.insert(std::string(iter->first), expansion_t(iter->second));
    ASSERT_TRUE(success) << "Failed to insert rule " << iter->first;
  }
  EXPECT_FALSE(grammar.empty()) << "Grammar is empty after inserting rules";
  EXPECT_EQ(grammar.size(), rules.size()) << "Grammar has wrong size after inserting rules";

  // Check direct expansions.
  for(auto iter = rules.begin(); iter != rules.end(); ++iter)
  {
    auto rule = grammar.expand(iter->first);
    EXPECT_EQ(rule->first, iter->first) << "Wrong name for the direct expansion of rule " << iter->first;
    EXPECT_EQ(rule->second, rules[iter->first]) << "Wrong direct expansion for rule " << iter->first;
  }
  {
    std::string nonexistent = "nonexistent";
    auto no_rule = grammar.expand(nonexistent);
    EXPECT_EQ(no_rule, grammar.no_rule()) << "Nonexistent rule has an expansion";
  }

  // Iterators in both directions.
  for(auto iter = expansions.begin(); iter != expansions.end(); ++iter)
  {
    std::string first = grammar.first_segment(iter->first);
    EXPECT_EQ(first, iter->second.front().first) << "Wrong first segment for rule " << iter->first;

    GFAGrammarIterator fwd_iter = grammar.iter(iter->first, false);
    EXPECT_FALSE(fwd_iter.empty()) << "Forward iterator is empty for rule " << iter->first;
    expansion_t forward = this->collect(fwd_iter);
    EXPECT_TRUE(fwd_iter.empty()) << "Forward iterator was not exhausted for rule " << iter->first;
    EXPECT_EQ(forward, iter->second) << "Wrong forward expansion for rule " << iter->first;

    expansion_t reverse_truth = this->reverse(iter->second);
    GFAGrammarIterator rev_iter = grammar.iter(iter->first, true);
    EXPECT_FALSE(rev_iter.empty()) << "Reverse iterator is empty for rule " << iter->first;
    expansion_t reverse = this->collect(rev_iter);
    EXPECT_TRUE(rev_iter.empty()) << "Reverse iterator was not exhausted for rule " << iter->first;
    EXPECT_EQ(reverse, reverse_truth) << "Wrong reverse expansion for rule " << iter->first;
  }
  {
    std::string nonexistent = "nonexistent";
    GFAGrammarIterator no_iter = grammar.iter(nonexistent, false);
    EXPECT_TRUE(no_iter.empty()) << "Iterator is not empty for nonexistent rule";
    EXPECT_EQ(no_iter.next(), std::make_pair(std::string_view(), false)) << "Iterator returned a value for nonexistent rule";
    std::string first = grammar.first_segment(nonexistent);
    EXPECT_EQ(first, nonexistent) << "Wrong first segment for a symbol that is not a rule";
  }

  // Validation.
  NaiveGraph source;
  for(nid_t id = 1; id <= 8; id++)
  {
    source.create_node(id, "ACGT");
  }
  EXPECT_NO_THROW(grammar.validate(source)) << "Valid grammar failed validation";
}

TEST_F(GFAGrammarTest, SpecialCases)
{
  {
    expansion_t correct { { "correct", false } };
    expansion_t incorrect { { "incorrect", false } };
    GFAGrammar grammar;
    grammar.insert("A", expansion_t(correct));
    bool success = grammar.insert("A", expansion_t(incorrect));
    EXPECT_FALSE(success) << "Inserted duplicate rule";
    auto rule = grammar.expand("A");
    EXPECT_EQ(rule->second, correct) << "Duplicate rule overwrote original";
  }

  {
    GFAGrammar grammar;
    grammar.insert("A", expansion_t{ { "A", false }, { "1", false } });
    NaiveGraph source;
    source.create_node(1, "ACGT");
    EXPECT_THROW(grammar.validate(source), std::runtime_error) << "Simple cycle passed validation";
  }

  {
    std::unordered_map<std::string, expansion_t> rules
    {
      { "A", { { "1", false }, { "2", false }, { "3", false } } }, // >1>2>3
      { "B", { { "4", false }, { "5", true } } },                  // >4<5
      { "C", { { "6", true }, { "7", true }, { "8", false }, { "F", false } } }, // <6<7>8>F
      { "D", { { "A", false }, { "B", true } } },                  // >A<B
      { "E", { { "B", false }, { "C", false } } },                 // >B>C
      { "F", { { "D", false }, { "E", false } } },                 // >D>E
    };
    GFAGrammar grammar;
    for(auto iter = rules.begin(); iter != rules.end(); ++iter)
    {
      grammar.insert(std::string(iter->first), expansion_t(iter->second));
    }
    NaiveGraph source;
    for(nid_t id = 1; id <= 8; id++)
    {
      source.create_node(id, "ACGT");
    }
    EXPECT_THROW(grammar.validate(source), std::runtime_error) << "Indirect cycle passed validation";
  }

  {
    GFAGrammar grammar;
    grammar.insert("A", expansion_t{ { "B", false }, { "1", false } });
    NaiveGraph source;
    source.create_node(1, "ACGT");
    EXPECT_THROW(grammar.validate(source), std::runtime_error) << "Undefined symbol passed validation";
  }

  {
    GFAGrammar grammar;
    grammar.insert("A", expansion_t{ { "1", false }, { "B", false } });
    grammar.insert("B", expansion_t{ { "2", false }, { "3", false } });
    NaiveGraph source;
    std::string sequence = "GATTACA";
    source.translate_segment("B", sequence, 3); // Name clash; translates to nodes 1 to 3.
    EXPECT_THROW(grammar.validate(source), std::runtime_error) << "Name clash passed validation";
  }

  {
    GFAGrammar grammar;
    grammar.insert("", expansion_t{ { "1", false }, { "2", false } });
    NaiveGraph source;
    source.create_node(1, "ACGT");
    source.create_node(2, "TGCA");
    EXPECT_THROW(grammar.validate(source), std::runtime_error) << "Empty rule name passed validation";
  }

  {
    GFAGrammar grammar;
    grammar.insert("A", expansion_t{ });
    NaiveGraph source;
    EXPECT_THROW(grammar.validate(source), std::runtime_error) << "Empty rule passed validation";
  }

  {
    GFAGrammar grammar;
    grammar.insert("A", expansion_t{ { "1", false } });
    NaiveGraph source;
    source.create_node(1, "ACGT");
    EXPECT_THROW(grammar.validate(source), std::runtime_error) << "Trivial rule passed validation";
  }
}

//------------------------------------------------------------------------------

} // namespace
