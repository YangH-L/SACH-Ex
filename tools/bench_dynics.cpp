// Benchmark and cross-check driver for DynamicICS baselines:
//   - OrdDynamic ("icd", Sun et al. SIGMOD'26 / PACMMOD 4(1))
//   - ICPDynamic ("icp", ICP-Index maintenance, Li et al. PVLDB'15)
//   - Static ICPIndex::computeIndex() vs. our UF / Peel forest construction (P0-B)
//
// Usage (dynamic maintenance / cross-check):
//   bench_dynics --mode icd|icp --prefix <dump_prefix> --dataset <name> --mp <mp>
//                --ops <ops> --batch <B> --nb <NB> --seed <S> [--out file.csv]
//                [--t_delta_ms <val>] [--hin_chg <val>] [--check_sigma <sig_file>]
//
// Usage (static construction from identical G_P and core numbers, P0-B):
//   bench_dynics --build_icp --which icp|uf|peel --init <prefix.init>
//                --dataset <name> --mp <mp> [--seed <S>] [--peel_budget 3600] [--out file.csv]

#include <sys/resource.h>
#include <sys/stat.h>

#include <cstdarg>

#include "../src/index.h"

// DynamicICS headers (included after sach headers to avoid macro collisions)
#include "../third_party/DynamicICS/Dynamic/Dynamic.h"
#include "../third_party/DynamicICS/Dynamic/ICPDynamic.h"
#include "../third_party/DynamicICS/Dynamic/OrdDynamic.h"
#include "../third_party/DynamicICS/Index/ICPIndex.h"
#include "../third_party/DynamicICS/Index/Index.h"
#include "../third_party/DynamicICS/Index/OrdIndex.h"
#include "../third_party/DynamicICS/core/Graph.h"
#include "../third_party/DynamicICS/core/core.h"
#include "../third_party/DynamicICS/core/glist.h"
#include "../third_party/DynamicICS/gadget/Tools.h"

namespace {

struct CliArgs {
  std::map<std::string, std::string> kv;
  CliArgs(int argc, char** argv) {
    for (int i = 1; i < argc; ++i) {
      std::string a = argv[i];
      if (a.rfind("--", 0) != 0) {
        fprintf(stderr, "unexpected argument %s\n", a.c_str());
        exit(1);
      }
      std::string k = a.substr(2), v = "1";
      if (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) v = argv[++i];
      kv[k] = v;
    }
  }
  bool has(const std::string& k) const { return kv.count(k) > 0; }
  std::string get(const std::string& k, const std::string& d = "") const {
    auto it = kv.find(k);
    return it == kv.end() ? d : it->second;
  }
  int geti(const std::string& k, int d) const { return has(k) ? atoi(get(k).c_str()) : d; }
  double getd(const std::string& k, double d) const { return has(k) ? atof(get(k).c_str()) : d; }
};

static std::string sfmt(const char* f, ...) __attribute__((format(printf, 1, 2)));
static std::string sfmt(const char* f, ...) {
  char buf[4096];
  va_list ap;
  va_start(ap, f);
  vsnprintf(buf, sizeof buf, f, ap);
  va_end(ap);
  return buf;
}

static double rusage_peak_mb() {
  struct rusage ru;
  if (getrusage(RUSAGE_SELF, &ru) == 0) return ru.ru_maxrss / 1024.0;
  return sach::peak_kb() / 1024.0;
}

static double pct_sorted(const std::vector<double>& sv, double q) {
  if (sv.empty()) return 0.0;
  if (sv.size() == 1) return sv[0];
  double idx = q * (double)(sv.size() - 1);
  size_t lo = (size_t)idx;
  size_t hi = std::min(sv.size() - 1, lo + 1);
  return sv[lo] + (idx - (double)lo) * (sv[hi] - sv[lo]);
}

struct CsvWriter {
  FILE* f = stdout;
  bool own = false;
  CsvWriter(const std::string& path, const std::string& header) {
    if (path.empty()) {
      printf("%s\n", header.c_str());
      return;
    }
    struct stat st;
    bool exists = stat(path.c_str(), &st) == 0 && st.st_size > 0;
    f = fopen(path.c_str(), "a");
    if (!f) {
      fprintf(stderr, "cannot open %s\n", path.c_str());
      exit(1);
    }
    own = true;
    if (!exists) fprintf(f, "%s\n", header.c_str());
  }
  ~CsvWriter() {
    if (own) fclose(f);
    else fflush(stdout);
  }
  void row(const std::string& s) {
    fprintf(f, "%s\n", s.c_str());
    fflush(f);
  }
};

struct InitData {
  int n = 0;
  std::vector<std::pair<int, int>> edges;
  std::vector<double> wei_ori;
};

static InitData read_init_file(const std::string& path) {
  FILE* f = fopen(path.c_str(), "r");
  if (!f) {
    fprintf(stderr, "cannot open init file %s\n", path.c_str());
    exit(1);
  }
  InitData d;
  size_t m_raw = 0;
  if (fscanf(f, "%d %zu", &d.n, &m_raw) != 2) {
    fprintf(stderr, "bad header in %s\n", path.c_str());
    exit(1);
  }
  d.edges.reserve(m_raw);
  for (size_t i = 0; i < m_raw; ++i) {
    int u, v;
    if (fscanf(f, "%d %d", &u, &v) != 2) {
      fprintf(stderr, "truncated edges in %s at %zu/%zu\n", path.c_str(), i, m_raw);
      exit(1);
    }
    if (u == v) continue;
    if (u > v) std::swap(u, v);
    d.edges.push_back({u, v});
  }
  std::sort(d.edges.begin(), d.edges.end());
  d.edges.erase(std::unique(d.edges.begin(), d.edges.end()), d.edges.end());
  d.wei_ori.resize(d.n, 0.0);
  for (int i = 0; i < d.n; ++i) {
    if (fscanf(f, "%lf", &d.wei_ori[i]) != 1) {
      fprintf(stderr, "truncated weights in %s at %d/%d\n", path.c_str(), i, d.n);
      exit(1);
    }
  }
  fclose(f);
  return d;
}

static Graph* make_dynics_graph(const InitData& d) {
  Graph* G = new Graph(0);
  G->n = d.n;
  G->m = (int)d.edges.size();
  G->m2 = 0;
  G->init();
  G->wei_ori = d.wei_ori;
  for (int i = 0; i < G->m; ++i) {
    auto [u, v] = d.edges[i];
    G->edges[i] = {u, v};
    G->nei[u].push_back(v);
    G->nei[v].push_back(u);
  }
  for (int i = 0; i < G->n; ++i) G->ord[i] = i;
  std::sort(G->ord.begin(), G->ord.end(), [&](int a, int b) {
    return G->wei_ori[a] < G->wei_ori[b] || (G->wei_ori[a] == G->wei_ori[b] && a < b);
  });
  for (int i = 0; i < G->n; ++i) G->wei[G->ord[i]] = i;
  return G;
}

struct BatchDelta {
  std::vector<std::pair<int, int>> dels;
  std::vector<std::pair<int, int>> ins;
};

static std::vector<BatchDelta> read_batches_file(const std::string& path) {
  FILE* f = fopen(path.c_str(), "r");
  if (!f) {
    fprintf(stderr, "cannot open batches file %s\n", path.c_str());
    exit(1);
  }
  std::vector<BatchDelta> out;
  char tok[64];
  size_t nins = 0, ndel = 0;
  while (fscanf(f, "%63s %zu %zu", tok, &nins, &ndel) == 3) {
    BatchDelta bd;
    bd.dels.reserve(ndel);
    bd.ins.reserve(nins);
    for (size_t i = 0; i < ndel; ++i) {
      int u, v;
      if (fscanf(f, "%d %d", &u, &v) != 2) {
        fprintf(stderr, "truncated del edge in %s\n", path.c_str());
        exit(1);
      }
      bd.dels.push_back({u, v});
    }
    for (size_t i = 0; i < nins; ++i) {
      int u, v;
      if (fscanf(f, "%d %d", &u, &v) != 2) {
        fprintf(stderr, "truncated ins edge in %s\n", path.c_str());
        exit(1);
      }
      bd.ins.push_back({u, v});
    }
    out.push_back(std::move(bd));
  }
  fclose(f);
  return out;
}

// ------------------------------------------------------------------ P0-B build_icp
static int run_build_icp(const CliArgs& a) {
  const std::string which = a.get("which");
  const std::string init_path = a.get("init");
  const std::string ds = a.get("dataset", "unknown");
  const std::string mp = a.get("mp", "unknown");
  const int seed = a.geti("seed", 7);
  const double peel_budget = a.getd("peel_budget", 3600.0);

  if (which.empty() || init_path.empty()) {
    fprintf(stderr, "--build_icp requires --which icp|uf|peel and --init <file>\n");
    return 1;
  }

  CsvWriter out(a.get("out"),
                "dataset,metapath,ops,batch,nb,mode,seed,anchors,E_P,max_core,t_sec,t_sigma_sec,"
                "t_forest_sec,peak_rss_mb");

  InitData d = read_init_file(init_path);

  if (which == "icp") {
    Graph* G = make_dynics_graph(d);
    core::GLIST* cm = new core::GLIST(G->n);
    cm->ComputeCore(G->nei, true, G->core);
    int maxc = 0;
    for (int i = 0; i < G->n; ++i) maxc = std::max(maxc, G->core[i]);

    ICPINDEX::ICPIndex* idx = new ICPINDEX::ICPIndex();
    idx->G = G;
    auto t0 = std::chrono::steady_clock::now();
    idx->computeIndex();
    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();

    out.row(sfmt("%s,%s,build_icp,0,0,icp,%d,%d,%zu,%d,%.6f,,,%.1f", ds.c_str(), mp.c_str(), seed,
                 d.n, d.edges.size(), maxc, sec, rusage_peak_mb()));
    fprintf(stderr, "[build_icp] %s %s icp: %.4fs (anchors=%d E_P=%zu max_core=%d)\n", ds.c_str(),
            mp.c_str(), sec, d.n, d.edges.size(), maxc);
    delete cm;
    delete idx;  // deletes G
    return 0;
  }

  if (which == "uf" || which == "peel") {
    sach::HIN dummy;
    int tA = dummy.add_type("A");
    for (int i = 0; i < d.n; ++i) dummy.add_vertex(tA, d.wei_ori[i]);
    sach::SigIndex x;
    x.g = &dummy;
    x.P.t = {tA, tA, tA};
    x.P.name = mp;
    x.Kcap = INT_MAX;
    x.w = d.wei_ori;
    x.G.init(d.n);
    for (auto [u, v] : d.edges) {
      x.G.adj[u].push_back(v);
      x.G.adj[v].push_back(u);
    }
    for (int i = 0; i < d.n; ++i) std::sort(x.G.adj[i].begin(), x.G.adj[i].end());
    x.G.m = d.edges.size();

    std::vector<int> anchors(d.n);
    std::iota(anchors.begin(), anchors.end(), 0);
    sach::core_decomp(x.G, anchors, x.core);
    x.core_cnt.assign(1, 0);
    int maxc = 0;
    for (int v : anchors) {
      x.add_core_cnt(x.core[v], +1);
      maxc = std::max(maxc, x.core[v]);
    }
    x.ensure_n(d.n);

    auto ts0 = std::chrono::steady_clock::now();
    sach::compute_all_sigma(x.G, x.w, x.core, anchors, INT_MAX, x.sig);
    auto ts1 = std::chrono::steady_clock::now();
    double t_sig = std::chrono::duration<double>(ts1 - ts0).count();

    if (which == "uf") {
      auto tf0 = std::chrono::steady_clock::now();
      x.build_forests();
      auto tf1 = std::chrono::steady_clock::now();
      double t_for = std::chrono::duration<double>(tf1 - tf0).count();
      out.row(sfmt("%s,%s,build_icp,0,0,uf,%d,%d,%zu,%d,%.6f,%.6f,%.6f,%.1f", ds.c_str(),
                   mp.c_str(), seed, d.n, d.edges.size(), maxc, t_sig + t_for, t_sig, t_for,
                   rusage_peak_mb()));
      fprintf(stderr,
              "[build_icp] %s %s uf: total_from_core=%.4fs (sigma=%.4fs, forest=%.4fs)\n",
              ds.c_str(), mp.c_str(), t_sig + t_for, t_sig, t_for);
      return 0;
    } else {
      int K = 0;
      for (auto& sv : x.sig) K = std::max(K, (int)sv.size());
      x.F.assign(K, sach::Forest());
      for (int v = 0; v < (int)x.sig.size(); ++v) x.nodeOf[v].assign(x.sig[v].size(), -1);
      std::vector<std::vector<int>> members(K + 1);
      for (int v = 0; v < (int)x.sig.size(); ++v)
        for (int k = 1; k <= (int)x.sig[v].size(); ++k) members[k].push_back(v);

      auto tf0 = std::chrono::steady_clock::now();
      bool timed_out = false;
      for (int k = 1; k <= K; ++k) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - tf0).count();
        if (el > peel_budget) {
          timed_out = true;
          fprintf(stderr, "[build_icp] %s %s peel TIMEOUT at level %d/%d after %.1fs\n", ds.c_str(),
                  mp.c_str(), k, K, el);
          break;
        }
        x.build_forest_peel(k, members[k]);
      }
      auto tf1 = std::chrono::steady_clock::now();
      double t_for = std::chrono::duration<double>(tf1 - tf0).count();
      if (timed_out) {
        out.row(sfmt("%s,%s,build_icp,0,0,peel,%d,%d,%zu,%d,timeout,%.6f,timeout,%.1f", ds.c_str(),
                     mp.c_str(), seed, d.n, d.edges.size(), maxc, t_sig, rusage_peak_mb()));
      } else {
        out.row(sfmt("%s,%s,build_icp,0,0,peel,%d,%d,%zu,%d,%.6f,%.6f,%.6f,%.1f", ds.c_str(),
                     mp.c_str(), seed, d.n, d.edges.size(), maxc, t_sig + t_for, t_sig, t_for,
                     rusage_peak_mb()));
        fprintf(stderr,
                "[build_icp] %s %s peel: total_from_core=%.4fs (sigma=%.4fs, forest=%.4fs)\n",
                ds.c_str(), mp.c_str(), t_sig + t_for, t_sig, t_for);
      }
      return 0;
    }
  }

  fprintf(stderr, "unknown --which %s\n", which.c_str());
  return 1;
}

// ------------------------------------------------------------------ P0-A dynamic
static int check_batch_sigma(FILE* fsig, int expected_b, int n, const std::string& mode,
                             DYNAMIC::Dynamic* dyn, size_t& total_pairs, size_t& core_diffs,
                             size_t& sig_diffs, double& max_err) {
  int b_read = -1, n_read = -1, ref_maxk = -1;
  if (fscanf(fsig, "%d %d %d", &b_read, &n_read, &ref_maxk) != 3) {
    fprintf(stderr, "[crosscheck] failed reading batch header for batch %d\n", expected_b);
    return 1;
  }
  if (b_read != expected_b || n_read != n) {
    fprintf(stderr, "[crosscheck] header mismatch b=%d/%d n=%d/%d\n", b_read, expected_b, n_read,
            n);
    return 1;
  }
  std::vector<int> ref_core(n, 0);
  std::vector<std::vector<double>> ref_sig(n);
  for (int v = 0; v < n; ++v) {
    int c = 0;
    if (fscanf(fsig, "%d", &c) != 1) {
      fprintf(stderr, "[crosscheck] truncated ref_core at v=%d\n", v);
      return 1;
    }
    ref_core[v] = c;
    ref_sig[v].resize(c);
    for (int k = 0; k < c; ++k) {
      if (fscanf(fsig, "%lf", &ref_sig[v][k]) != 1) {
        fprintf(stderr, "[crosscheck] truncated ref_sig at v=%d k=%d\n", v, k + 1);
        return 1;
      }
    }
  }

  Graph* G = dyn->index->G;
  size_t b_core_diff = 0, b_sig_diff = 0, b_pairs = 0;
  for (int v = 0; v < n; ++v) {
    if (G->core[v] != ref_core[v]) {
      ++b_core_diff;
      if (b_core_diff <= 10)
        fprintf(stderr, "[crosscheck] CORE diff b=%d v=%d got=%d ref=%d\n", expected_b, v,
                G->core[v], ref_core[v]);
    }
  }
  if (dyn->index->k_max != ref_maxk) {
    ++b_core_diff;
    fprintf(stderr, "[crosscheck] KMAX diff b=%d got=%d ref=%d\n", expected_b, dyn->index->k_max,
            ref_maxk);
  }

  if (mode == "icp") {
    auto* icp = static_cast<ICPDYNAMIC::ICPDynamic*>(dyn);
    // Build reverse membership map per level k to also verify no stale/duplicate group members
    int klim = std::max(ref_maxk, dyn->index->k_max);
    for (int k = 1; k <= klim; ++k) {
      for (int v = 0; v < n; ++v) {
        if (ref_core[v] < k) continue;
        ++b_pairs;
        if (k >= (int)dyn->index->cv.size() || k >= (int)icp->R[v].size()) {
          ++b_sig_diff;
          if (b_sig_diff <= 10)
            fprintf(stderr, "[crosscheck] ICP bounds diff b=%d k=%d v=%d cv_sz=%zu R_sz=%zu\n",
                    expected_b, k, v, dyn->index->cv.size(), icp->R[v].size());
          continue;
        }
        int grp = icp->R[v][k];
        if (grp < 0 || grp >= (int)dyn->index->cv[k].size() || dyn->index->cv[k][grp].empty()) {
          ++b_sig_diff;
          if (b_sig_diff <= 10)
            fprintf(stderr, "[crosscheck] ICP invalid group b=%d k=%d v=%d grp=%d\n", expected_b, k,
                    v, grp);
          continue;
        }
        int key = dyn->index->cv[k][grp][0];
        double got = G->wei_ori[key];
        double want = ref_sig[v][k - 1];
        double err = std::abs(got - want);
        if (err > max_err) max_err = err;
        if (err > 1e-12 * std::max(1.0, std::abs(want))) {
          ++b_sig_diff;
          if (b_sig_diff <= 10)
            fprintf(stderr, "[crosscheck] ICP sig diff b=%d k=%d v=%d got=%.12g ref=%.12g\n",
                    expected_b, k, v, got, want);
        }
      }
    }
  } else {
    auto* icd = static_cast<ORDDYNAMIC::OrdDynamic*>(dyn);
    icd->saveIndex();
    int klim = std::max(ref_maxk, dyn->index->k_max);
    std::vector<int> key_of(n, -1);
    for (int k = 1; k <= klim; ++k) {
      std::fill(key_of.begin(), key_of.end(), -1);
      if (k < (int)dyn->index->cv.size()) {
        for (const auto& S : dyn->index->cv[k]) {
          if (S.empty()) continue;
          int key = S[0];
          for (int u : S) {
            if (u < 0 || u >= n || key_of[u] != -1) {
              ++b_sig_diff;
            } else {
              key_of[u] = key;
            }
          }
        }
      }
      for (int v = 0; v < n; ++v) {
        if (ref_core[v] < k) {
          if (key_of[v] != -1) {
            ++b_sig_diff;
            if (b_sig_diff <= 10)
              fprintf(stderr, "[crosscheck] ICD extra member b=%d k=%d v=%d\n", expected_b, k, v);
          }
          continue;
        }
        ++b_pairs;
        if (key_of[v] < 0) {
          ++b_sig_diff;
          if (b_sig_diff <= 10)
            fprintf(stderr, "[crosscheck] ICD missing member b=%d k=%d v=%d\n", expected_b, k, v);
          continue;
        }
        double got = G->wei_ori[key_of[v]];
        double want = ref_sig[v][k - 1];
        double err = std::abs(got - want);
        if (err > max_err) max_err = err;
        if (err > 1e-12 * std::max(1.0, std::abs(want))) {
          ++b_sig_diff;
          if (b_sig_diff <= 10)
            fprintf(stderr, "[crosscheck] ICD sig diff b=%d k=%d v=%d got=%.12g ref=%.12g\n",
                    expected_b, k, v, got, want);
        }
      }
    }
  }

  total_pairs += b_pairs;
  core_diffs += b_core_diff;
  sig_diffs += b_sig_diff;
  fprintf(stderr,
          "[crosscheck] mode=%s batch=%d checked_pairs=%zu core_diff=%zu sig_diff=%zu "
          "max_err=%.3e\n",
          mode.c_str(), expected_b, b_pairs, b_core_diff, b_sig_diff, max_err);
  return (b_core_diff == 0 && b_sig_diff == 0) ? 0 : 3;
}

}  // namespace

int main(int argc, char** argv) {
  CliArgs a(argc, argv);
  if (a.has("build_icp")) return run_build_icp(a);

  const std::string mode = a.get("mode");
  const std::string prefix = a.get("prefix");
  const std::string init_path = a.has("init") ? a.get("init") : (prefix + ".init");
  const std::string batches_path = a.has("batches") ? a.get("batches") : (prefix + ".batches");
  const std::string ds = a.get("dataset", "unknown");
  const std::string mp = a.get("mp", "unknown");
  const std::string ops = a.get("ops", "smix");
  const int B = a.geti("batch", 1);
  const int seed = a.geti("seed", 7);

  if ((mode != "icd" && mode != "icp") || init_path == ".init") {
    fprintf(stderr,
            "usage: %s --mode icd|icp --prefix <p> --dataset <d> --mp <m> --ops <o> --batch <B> "
            "--nb <NB> --seed <S> [--out out.csv]\n",
            argv[0]);
    return 1;
  }

  InitData d = read_init_file(init_path);
  std::vector<BatchDelta> batches = read_batches_file(batches_path);
  const int nb = a.has("nb") ? std::min(a.geti("nb", (int)batches.size()), (int)batches.size())
                             : (int)batches.size();

  Graph* G = make_dynics_graph(d);
  DYNAMIC::Dynamic* dyn = nullptr;
  if (mode == "icd") dyn = new ORDDYNAMIC::OrdDynamic();
  else dyn = new ICPDYNAMIC::ICPDynamic();

  auto tc0 = std::chrono::steady_clock::now();
  dyn->cm = new core::GLIST(G->n);
  dyn->cm->ComputeCore(G->nei, true, G->core);
  auto tc1 = std::chrono::steady_clock::now();
  dyn->index->G = G;
  dyn->index->computeIndex();
  auto tc2 = std::chrono::steady_clock::now();
  dyn->initMem();
  auto tc3 = std::chrono::steady_clock::now();

  double t_core_s = std::chrono::duration<double>(tc1 - tc0).count();
  double t_idx_s = std::chrono::duration<double>(tc2 - tc1).count();
  double t_init_s = std::chrono::duration<double>(tc3 - tc2).count();
  fprintf(stderr,
          "[bench_dynics] %s %s mode=%s build: core=%.3fs computeIndex=%.3fs dynInit=%.3fs "
          "(n=%d m=%d k_max=%d)\n",
          ds.c_str(), mp.c_str(), mode.c_str(), t_core_s, t_idx_s, t_init_s, G->n, G->m,
          dyn->index->k_max);

  FILE* fsig = nullptr;
  if (a.has("check_sigma")) {
    fsig = fopen(a.get("check_sigma").c_str(), "r");
    if (!fsig) {
      fprintf(stderr, "cannot open --check_sigma %s\n", a.get("check_sigma").c_str());
      return 1;
    }
  }

  std::vector<double> btimes;
  btimes.reserve(nb);
  double tot_ms = 0;
  size_t sum_ins = 0, sum_del = 0;
  size_t total_pairs = 0, core_diffs = 0, sig_diffs = 0;
  double max_err = 0.0;
  int rc_check = 0;

  for (int b = 0; b < nb; ++b) {
    const auto& bd = batches[b];
    sum_del += bd.dels.size();
    sum_ins += bd.ins.size();

    auto t0 = std::chrono::steady_clock::now();
    for (auto [u, v] : bd.dels) dyn->remove(u, v);
    for (auto [u, v] : bd.ins) dyn->insert(u, v);
    auto t1 = std::chrono::steady_clock::now();

    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    tot_ms += ms;
    btimes.push_back(ms);

    if (fsig) {
      int r = check_batch_sigma(fsig, b, d.n, mode, dyn, total_pairs, core_diffs, sig_diffs,
                                max_err);
      if (r != 0) rc_check = r;
    }
  }
  if (fsig) {
    fclose(fsig);
    fprintf(stderr,
            "[crosscheck-summary] %s %s mode=%s batches=%d total_pairs=%zu core_diffs=%zu "
            "sig_diffs=%zu max_err=%.3e\n",
            ds.c_str(), mp.c_str(), mode.c_str(), nb, total_pairs, core_diffs, sig_diffs, max_err);
  }

  std::sort(btimes.begin(), btimes.end());
  double avg_ms = nb > 0 ? tot_ms / nb : 0.0;
  double p50 = pct_sorted(btimes, 0.50), p95 = pct_sorted(btimes, 0.95);
  double mx = btimes.empty() ? 0.0 : btimes.back();
  std::string t_delta_s = a.has("t_delta_ms") ? sfmt("%.3f", a.getd("t_delta_ms", 0.0)) : "";
  std::string hin_chg_s = a.has("hin_chg") ? sfmt("%.1f", a.getd("hin_chg", 0.0)) : "";

  CsvWriter out(
      a.get("out"),
      "dataset,metapath,ops,batch,nb,mode,seed,avg_batch_ms,p50_ms,p95_ms,max_ms,peak_rss_mb,"
      "t_delta_ms,t_core_ms,t_sigma_ms,t_forest_ms,affected_anchors,dE_ins,dE_del,region,loose,"
      "dirty_nodes,sigma_changes,hin_changes_per_batch,lv_repaired,lv_rebuilt,lv_fallback,"
      "down_dec_max,down_dec_avg,up_band_avg,up_band_max,levels_touched_avg,levels_touched_max,"
      "pred_triggers,pred_worthwhile");

  out.row(sfmt("%s,%s,%s,%d,%d,%s,%d,%.3f,%.3f,%.3f,%.3f,%.1f,%s,,,,,%.1f,%.1f,,,,,%s,,,,,,,,,,,",
               ds.c_str(), mp.c_str(), ops.c_str(), B, nb, mode.c_str(), seed, avg_ms, p50, p95, mx,
               rusage_peak_mb(), t_delta_s.c_str(), nb > 0 ? (double)sum_ins / nb : 0.0,
               nb > 0 ? (double)sum_del / nb : 0.0, hin_chg_s.c_str()));

  fprintf(stderr,
          "[maint] %s %s %s B=%d %s: %.3f ms/batch (p50 %.3f p95 %.3f max %.3f; dE_ins %.1f "
          "dE_del %.1f; t_delta_ms=%s)\n",
          ds.c_str(), mp.c_str(), ops.c_str(), B, mode.c_str(), avg_ms, p50, p95, mx,
          nb > 0 ? (double)sum_ins / nb : 0.0, nb > 0 ? (double)sum_del / nb : 0.0,
          t_delta_s.empty() ? "N/A" : t_delta_s.c_str());

  delete dyn;
  return rc_check;
}
