// Standalone two-line DNA-pair benchmark using BlowTorch MIDDLE-gap wrappers.
// Build from the gap_aligner_test root CMake project (see target below).
#include <algorithm>
#include <array>
#include <chrono>
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <tuple>
#include <vector>

#include <biovoltron/utility/istring.hpp>
#include "inexact_match/global_alignment_block.hpp"
#include "inexact_match/global_alignment_ksw2.hpp"
#include "inexact_match/global_alignment_striped.hpp"
#include "inexact_match/global_alignment_wfa.hpp"

namespace {

struct Pair {
  biovoltron::istring ref;
  biovoltron::istring que;
};

struct Options {
  std::vector<std::string> datasets;
  std::vector<std::string> aligners{"block", "ksw2", "ksw2_exact", "wfa", "striped"};
  std::size_t max_pairs = std::numeric_limits<std::size_t>::max();
  int repeats = 1;
  bool paper_scoring = false;
  bool explicit_aligners = false;
};

std::vector<std::string> split(std::string_view csv) {
  std::vector<std::string> out;
  std::size_t begin = 0;
  while (begin < csv.size()) {
    const auto end = csv.find(',', begin);
    const auto item = csv.substr(begin, end == std::string_view::npos ? end : end - begin);
    if (item.empty()) throw std::invalid_argument("empty aligner name");
    out.emplace_back(item);
    if (end == std::string_view::npos) break;
    begin = end + 1;
  }
  return out;
}

Options parse_options(int argc, char **argv) {
  Options opt;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto value = [&]() -> std::string {
      if (++i >= argc) throw std::invalid_argument("missing value for " + arg);
      return argv[i];
    };
    if (arg == "--dataset") opt.datasets.push_back(value());
    else if (arg == "--aligners") {
      opt.aligners = split(value());
      opt.explicit_aligners = true;
    }
    else if (arg == "--max-pairs") opt.max_pairs = std::stoull(value());
    else if (arg == "--repeat") opt.repeats = std::stoi(value());
    else if (arg == "--scoring") {
      const auto scoring = value();
      if (scoring != "blowtorch" && scoring != "paper")
        throw std::invalid_argument("--scoring must be blowtorch or paper");
      opt.paper_scoring = scoring == "paper";
    } else if (arg == "--help" || arg == "-h") {
      std::cout << "Usage: nanopore_bench_global_cpp [--dataset FILE]... "
                   "[--aligners block,ksw2,ksw2_exact,wfa,striped] "
                   "[--scoring blowtorch|paper] [--max-pairs N] [--repeat N]\n"
                   "Additional aligners: ksw2_band_1,ksw2_band_10,"
                   "ksw2_exact_band_1,ksw2_exact_band_10,wfa_adaptive (run-time WF-adaptive WFA).\n"
                   "The _xdrop binary accepts only --aligners wfa_xdrop.\n"
                   "Input: alternating reference and query DNA lines; output: CSV on stdout.\n";
      std::exit(0);
    } else throw std::invalid_argument("unknown option: " + arg);
  }
  if (opt.repeats < 1 || opt.max_pairs == 0 || opt.aligners.empty())
    throw std::invalid_argument("repeat and max-pairs must be positive; aligners must not be empty");
  if (opt.paper_scoring && !opt.explicit_aligners)
    opt.aligners.erase(std::remove(opt.aligners.begin(), opt.aligners.end(), "striped"), opt.aligners.end());
  if (opt.paper_scoring && std::find(opt.aligners.begin(), opt.aligners.end(), "striped") != opt.aligners.end())
    throw std::invalid_argument("striped's deletion gap parameters are fixed; omit it with --scoring paper");
#if WFA_HEURISTIC
  if (opt.aligners.size() != 1 || opt.aligners.front() != "wfa_xdrop")
    throw std::invalid_argument("xdrop binary accepts only --aligners wfa_xdrop");
#else
  if (std::find(opt.aligners.begin(), opt.aligners.end(), "wfa_xdrop") != opt.aligners.end())
    throw std::invalid_argument("wfa_xdrop requires nanopore_bench_global_cpp_xdrop");
#endif
  if (opt.datasets.empty()) {
    opt.datasets = {
      "lib/block-aligner/data/real.illumina.b10M.txt",
      "lib/block-aligner/data/real.ont.b10M.txt",
      "lib/block-aligner/data/seq_pairs.10kbps.5000.txt",
      "lib/block-aligner/data/seq_pairs.50kbps.10000.txt"};
  }
  return opt;
}

std::vector<Pair> load_pairs(const std::string &path, std::size_t max_pairs) {
  std::ifstream input(path);
  if (!input) throw std::runtime_error("cannot open " + path);
  std::vector<Pair> pairs;
  std::string ref, que;
  while (pairs.size() < max_pairs && std::getline(input, ref)) {
    if (!std::getline(input, que))
      throw std::runtime_error("odd number of lines in " + path);
    if (!ref.empty() && ref.back() == '\r') ref.pop_back();
    if (!que.empty() && que.back() == '\r') que.pop_back();
    for (auto *seq : {&ref, &que}) {
      for (char &base : *seq) {
        base = static_cast<char>(std::toupper(static_cast<unsigned char>(base)));
        if (base != 'A' && base != 'C' && base != 'G' && base != 'T' && base != 'N')
          throw std::runtime_error("non-ACGTN base in " + path);
      }
    }
    pairs.push_back({biovoltron::Codec::to_istring(ref), biovoltron::Codec::to_istring(que)});
  }
  if (pairs.empty()) throw std::runtime_error("no pairs in " + path);
  return pairs;
}

// Exact-max control. Unlike the Rust example, this uses the same 5x5 scoring
// matrix and persistent kalloc lifetime as BlowTorch's KSW2 MIDDLE wrapper.
class Ksw2Exact {
 public:
  Ksw2Exact(int match, int mismatch, int gap_open, int gap_extend, float band_percent)
      : gap_open_(gap_open), gap_extend_(gap_extend), band_percent_(band_percent) {
    matrix_.fill(static_cast<int8_t>(-mismatch));
    for (int i = 0; i < 5; ++i) matrix_[i * 5 + i] = static_cast<int8_t>(match);
#ifdef HAVE_KALLOC
    km_ = km_init();
    if (!km_) throw std::bad_alloc{};
#endif
  }
  ~Ksw2Exact() {
#ifdef HAVE_KALLOC
    km_destroy(km_);
#endif
  }
  Ksw2Exact(const Ksw2Exact &) = delete;
  Ksw2Exact &operator=(const Ksw2Exact &) = delete;

  auto align(biovoltron::istring_view ref, biovoltron::istring_view que) {
    const auto rn = ref.size(), qn = que.size();
    const int go = gap_open_ - gap_extend_;
    if (!rn || !qn) {
      const std::size_t n = rn ? rn : qn;
      const char op = rn ? 'D' : 'I';
      return std::tuple{n ? -go - static_cast<int>(n) * gap_extend_ : 0,
                        n ? biovoltron::Cigar{std::to_string(n) + op} : biovoltron::Cigar{}};
    }
    if (rn > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        qn > static_cast<std::size_t>(std::numeric_limits<int>::max()))
      throw std::runtime_error("pair too long for KSW2 int length");
    int band = -1;
    if (band_percent_ > 0.0f) {
      const auto max_len = std::max(rn, qn);
      const auto min_band = static_cast<int>(rn > qn ? rn - qn : qn - rn);
      band = std::max(static_cast<int>(biovoltron::percent_len(max_len, band_percent_)), min_band);
    }
    ksw_extz_t ez{};
    ksw_extz2_sse(km_, static_cast<int>(qn),
                  reinterpret_cast<const uint8_t *>(que.data()),
                  static_cast<int>(rn), reinterpret_cast<const uint8_t *>(ref.data()),
                  5, matrix_.data(), static_cast<int8_t>(go),
                  static_cast<int8_t>(gap_extend_), band, -1, 0, 0, &ez);
    auto cigar = biovoltron::detail::ksw2_cigar_to_bv(ez.cigar, ez.n_cigar, true);
    if (ez.cigar) kfree(km_, ez.cigar);
    return std::tuple{ez.score, cigar};
  }

 private:
  std::array<int8_t, 25> matrix_{};
  int gap_open_;
  int gap_extend_;
  float band_percent_;
  void *km_ = nullptr;
};

struct Result {
  double seconds = 0;
  std::int64_t score_sum = 0;
  std::size_t cigar_ops = 0;
  std::size_t invalid_cigars = 0;
};

template <typename Aligner>
Result time_pairs(Aligner &aligner, const std::vector<Pair> &pairs, float band_percent = 0) {
  Result result;
  for (const auto &pair : pairs) {
    const auto start = std::chrono::steady_clock::now();
    auto [score, cigar] = [&]() {
      if constexpr (std::is_same_v<Aligner, biovoltron::GlobalAlignmentKSW2<1,1,1,1>>) {
        if (band_percent > 0) return aligner.align(pair.ref, pair.que, band_percent);
      }
      return aligner.align(pair.ref, pair.que);
    }();
    result.seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    result.score_sum += score;
    result.cigar_ops += cigar.size();
    if (cigar.ref_size() != pair.ref.size() || cigar.read_size() != pair.que.size())
      ++result.invalid_cigars;
    // The CIGAR is discarded here, like a standalone per-pair call.
  }
  return result;
}

Result run_one(const std::string &name, const std::vector<Pair> &pairs, bool paper_scoring) {
  const int match = 2, mismatch = paper_scoring ? 4 : 3;
  const int gap_open = paper_scoring ? 6 : 3, gap_extend = paper_scoring ? 2 : 1;
  if (name == "block") {
    biovoltron::GlobalAlignmentBLOCK<1,1,1,1> aligner(match, mismatch, gap_open, gap_extend);
    return time_pairs(aligner, pairs);
  }
  if (name == "wfa" || name == "wfa_xdrop") {
    biovoltron::GlobalAlignmentWFA<1,1,1,1> aligner(match, mismatch, gap_open, gap_extend);
    return time_pairs(aligner, pairs);
  }
  if (name == "wfa_adaptive") {
    // WF-adaptive WFA chosen at run time, as in the unified replay driver (--aligner wfa_adaptive).
    biovoltron::GlobalAlignmentWFA<1,1,1,1> aligner(match, mismatch, gap_open, gap_extend, true);
    return time_pairs(aligner, pairs);
  }
  if (name == "striped") {
    // Exactly the four-field aggregate initialization in BlowTorch. The
    // deletion gap open/extend fields retain this wrapper's defaults (6/1).
    biovoltron::GlobalAlignmentStriped<1,1,1,1> aligner{
        static_cast<uint8_t>(match), static_cast<uint8_t>(mismatch),
        static_cast<uint8_t>(gap_open), static_cast<uint8_t>(gap_extend)};
    return time_pairs(aligner, pairs);
  }
  if (name == "ksw2" || name == "ksw2_band_1" || name == "ksw2_band_10") {
    biovoltron::GlobalAlignmentKSW2<1,1,1,1> aligner(match, mismatch, gap_open, gap_extend);
    const float band = name == "ksw2_band_1" ? 0.01f : name == "ksw2_band_10" ? 0.10f : 0.0f;
    return time_pairs(aligner, pairs, band);
  }
  if (name == "ksw2_exact" || name == "ksw2_exact_band_1" || name == "ksw2_exact_band_10") {
    const float band = name == "ksw2_exact_band_1" ? 0.01f :
                       name == "ksw2_exact_band_10" ? 0.10f : 0.0f;
    Ksw2Exact aligner(match, mismatch, gap_open, gap_extend, band);
    return time_pairs(aligner, pairs);
  }
  throw std::invalid_argument("unknown aligner: " + name);
}

} // namespace

int main(int argc, char **argv) {
  try {
    const auto opt = parse_options(argc, argv);
    std::cout << "dataset,aligner,scoring,round,pairs,alignment_seconds,mean_microseconds,score_sum,cigar_ops,invalid_cigars\n";
    for (const auto &path : opt.datasets) {
      const auto pairs = load_pairs(path, opt.max_pairs);
      const auto dataset = std::filesystem::path(path).filename().string();
      std::cerr << "Loaded " << pairs.size() << " pairs from " << path << '\n';
      for (int round = 1; round <= opt.repeats; ++round) {
        // Reverse alternate rounds to reduce systematic order bias.
        auto order = opt.aligners;
        if (round % 2 == 0) std::reverse(order.begin(), order.end());
        for (const auto &name : order) {
          const auto res = run_one(name, pairs, opt.paper_scoring);
          std::cout << dataset << ',' << name << ',' << (opt.paper_scoring ? "paper" : "blowtorch")
                    << ',' << round << ',' << pairs.size() << ',' << res.seconds << ','
                    << (res.seconds * 1e6 / pairs.size()) << ',' << res.score_sum << ','
                    << res.cigar_ops << ','
                    << res.invalid_cigars << '\n' << std::flush;
        }
      }
    }
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << '\n';
    return 1;
  }
}
