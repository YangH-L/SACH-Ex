// Experiment driver for the SACH re-implementation.
//
//   sach_exp <dataset_dir> stats  --mp M1,M2,...      dataset / projection statistics
//   sach_exp <dataset_dir> census [--hmax 2] [--mat_limit 1e8]   all meta-paths
//   sach_exp <dataset_dir> build  --mp M1,... [--kcap K] [--peel] [--peel_budget s]
//   sach_exp <dataset_dir> query  --mp M1,... [--ks 4,8,16] [--nq 100] [--nq_online N]
//                                 [--nq_basic N] [--budget s]
//   sach_exp <dataset_dir> effect --mp M1,... [--ks ...] [--nq 200] [--r 1,10,100]
//                                 [--effect2] [--labels file]
//   sach_exp <dataset_dir> maint  --mp M --ops ins|del|wgt|vins|vdel|mix|smix --batch B
//                                 --nb NB [--modes inc,hscci,comp,rebuild,rebuild_c,rebuild_idx,
//                                 inc_full,tree,nocert] [--kcap K] [--verify] [--rebuild_every R]
//                                 [--dump_delta prefix] [--dump_sigma file] [--tiebreak]
//                                 [--set k=v,...] [--check_pred]
//   sach_exp <dataset_dir> corr   --mp M1,M2,...
//   sach_exp <dataset_dir> replay --mp M --stream edges.txt --batch B [--max_nb NB]
//                                 [--modes inc,hscci,rebuild] [--kcap K] [--verify]
//                                 [--dump_delta prefix]
//   sach_exp <dataset_dir> stability --mp M [--ops mix] [--batch B] [--nb NB] [--ks 8] [--nq 100]
//   sach_exp <dataset_dir> community --mp M --q <vertex id> [--ks 4,8]
//
// Common options: --weights real|ind|corr|anti (significance values), --sample p
// (induced sub-HIN on a random fraction p of the vertices), --seed s, --name n
// (dataset name in the CSV), --out file.csv (append; header written once),
// --tiebreak (add 1e-9 * vertex_id to significance values).
#include <sys/resource.h>
#include <sys/stat.h>

#include <cstdarg>
#include <memory>

#include "../src/index.h"
#include "../src/online.h"

using namespace sach;

// ------------------------------------------------------------------ helpers
struct Args {
  std::map<string, string> kv;
  Args(int argc, char** argv, int from) {
    for (int i = from; i < argc; ++i) {
      string a = argv[i];
      if (a.rfind("--", 0) != 0) {
        fprintf(stderr, "unexpected argument %s\n", a.c_str());
        exit(1);
      }
      string key = a.substr(2), val = "1";
      if (i + 1 < argc && string(argv[i + 1]).rfind("--", 0) != 0) val = argv[++i];
      if (key == "set" && kv.count(key)) kv[key] += "," + val;
      else kv[key] = val;
    }
  }
  string get(const string& k, const string& d = "") const {
    auto it = kv.find(k);
    return it == kv.end() ? d : it->second;
  }
  int geti(const string& k, int d) const { return has(k) ? atoi(get(k).c_str()) : d; }
  double getd(const string& k, double d) const { return has(k) ? atof(get(k).c_str()) : d; }
  bool has(const string& k) const { return kv.count(k) > 0; }
  vector<string> list(const string& k, const string& d) const {
    vector<string> out;
    std::stringstream ss(get(k, d));
    string tok;
    while (std::getline(ss, tok, ','))
      if (!tok.empty()) out.push_back(tok);
    return out;
  }
};

static std::mt19937_64 RNG(1);
static double urand() { return (RNG() >> 11) * (1.0 / 9007199254740992.0); }
static int irand(int n) { return (int)(RNG() % (uint64_t)n); }

static string base_name(string p) {
  while (!p.empty() && p.back() == '/') p.pop_back();
  size_t s = p.find_last_of('/');
  return s == string::npos ? p : p.substr(s + 1);
}

static double rusage_peak_mb() {
  struct rusage ru;
  if (getrusage(RUSAGE_SELF, &ru) == 0) return ru.ru_maxrss / 1024.0;
  return peak_kb() / 1024.0;
}

static double pct_sorted(const vector<double>& sv, double q) {
  if (sv.empty()) return 0.0;
  if (sv.size() == 1) return sv[0];
  double idx = q * (double)(sv.size() - 1);
  size_t lo = (size_t)idx;
  size_t hi = std::min(sv.size() - 1, lo + 1);
  return sv[lo] + (idx - (double)lo) * (sv[hi] - sv[lo]);
}

struct Csv {
  FILE* f = stdout;
  bool own = false;
  Csv(const string& path, const string& header) {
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
  ~Csv() {
    if (own) fclose(f);
    else fflush(stdout);
  }
  void row(const string& s) {
    fprintf(f, "%s\n", s.c_str());
    fflush(f);
  }
};

static string fmt(const char* f, ...) __attribute__((format(printf, 1, 2)));
static string fmt(const char* f, ...) {
  char buf[4096];
  va_list ap;
  va_start(ap, f);
  vsnprintf(buf, sizeof buf, f, ap);
  va_end(ap);
  return buf;
}

// Induced sub-HIN on a random fraction p of the vertices (ids re-numbered).
static HIN subsample(const HIN& g, double p) {
  HIN h;
  for (auto& t : g.tname) h.add_type(t);
  vector<int> nid(g.n, -1);
  for (int v = 0; v < g.n; ++v)
    if (g.alive[v] && urand() < p) nid[v] = h.add_vertex(g.type[v], g.w[v]);
  for (int v = 0; v < g.n; ++v)
    if (nid[v] >= 0)
      for (int u : g.adj[v])
        if (u > v && nid[u] >= 0) h.push_raw(nid[v], nid[u]);
  h.finalize();
  return h;
}

// Synthetic significance for the anchor types: r = degree rank in [0,1],
// u ~ U[0,1): ind = u, corr = 0.8 r + 0.2 u, anti = 0.8 (1 - r) + 0.2 u.
static void synth_weights(HIN& g, const string& mode, const vector<int>& types) {
  for (int t : types) {
    vector<int> vs = g.vertices_of_type(t);
    std::shuffle(vs.begin(), vs.end(), RNG);
    std::stable_sort(vs.begin(), vs.end(),
                     [&](int a, int b) { return g.adj[a].size() < g.adj[b].size(); });
    double den = std::max<size_t>(1, vs.size() - 1);
    for (size_t i = 0; i < vs.size(); ++i) {
      double r = i / den, u = urand(), x;
      if (mode == "ind") x = u;
      else if (mode == "corr") x = 0.8 * r + 0.2 * u;
      else if (mode == "anti") x = 0.8 * (1 - r) + 0.2 * u;
      else {
        fprintf(stderr, "unknown --weights %s\n", mode.c_str());
        exit(1);
      }
      g.w[vs[i]] = x;
    }
  }
}

static vector<int> sample_queries(const HIN& g, const SigIndex& x, int k, int nq) {
  vector<int> pool;
  for (int v : g.vertices_of_type(x.P.anchor()))
    if (x.core[v] >= k && (int)x.sig[v].size() >= k) pool.push_back(v);
  vector<int> qs;
  if (pool.empty()) return qs;
  for (int i = 0; i < nq; ++i) qs.push_back(pool[irand((int)pool.size())]);
  return qs;
}

static double MB(size_t b) { return b / 1048576.0; }

static void configure(SigIndex& x, const HIN* g, const MetaPath& P, int kcap) {
  x.g = g;
  x.P = P;
  x.Kcap = kcap;
}

static void apply_set_opts(SigIndex& x, const Args& a) {
  if (!a.has("set")) return;
  for (auto& item : a.list("set", "")) {
    size_t eq = item.find('=');
    if (eq == string::npos) {
      fprintf(stderr, "invalid --set item '%s' (expected key=value)\n", item.c_str());
      exit(1);
    }
    string k = item.substr(0, eq), v = item.substr(eq + 1);
    if (k == "rebuild_ratio") x.rebuild_ratio = atof(v.c_str());
    else if (k == "down_budget") x.down_budget = atof(v.c_str());
    else if (k == "bulk_ratio") x.bulk_ratio = atof(v.c_str());
    else if (k == "large_min") x.large_min = (size_t)std::stoull(v);
    else if (k == "adaptive_batch") x.adaptive_batch = atoi(v.c_str()) != 0;
    else if (k == "batch_switch") x.batch_switch = atoi(v.c_str()) != 0;
    else if (k == "bulk_forest") x.bulk_forest = atoi(v.c_str()) != 0;
    else if (k == "bulk_sigma") x.bulk_sigma = atoi(v.c_str()) != 0;
    else if (k == "fallback_ratio" || k == "fb_ratio") x.fallback_ratio = atof(v.c_str());
    else if (k == "sigma_ratio") x.sigma_ratio = atof(v.c_str());
    else if (k == "hybrid_forest") x.hybrid_forest = atoi(v.c_str()) != 0;
    else if (k == "hybrid_sigma") x.hybrid_sigma = atoi(v.c_str()) != 0;
    else if (k == "adaptive_core") x.adaptive_core = atoi(v.c_str()) != 0;
    else if (k == "defer_recompute") x.defer_recompute = atoi(v.c_str()) != 0;
    else if (k == "certificates") x.certificates = atoi(v.c_str()) != 0;
    else {
      fprintf(stderr, "unknown --set key '%s'\n", k.c_str());
      exit(1);
    }
  }
}

static double jaccard(const vector<int>& a, const vector<int>& b) {
  if (a.empty() && b.empty()) return 1.0;
  size_t i = 0, j = 0, inter = 0;
  while (i < a.size() && j < b.size()) {
    if (a[i] < b[j]) ++i;
    else if (b[j] < a[i]) ++j;
    else {
      ++inter;
      ++i;
      ++j;
    }
  }
  return double(inter) / double(a.size() + b.size() - inter);
}

// ------------------------------------------------------------------- stats
static void run_stats(const HIN& g, const string& name, const Args& a) {
  Csv out(a.get("out"),
          "dataset,metapath,vertices,edges,anchors,B_P_entries,pair_work,E_P,max_core,sum_core,"
          "profile_runs,components,ops,batch,nb,mode,seed");
  int kcap = a.geti("kcap", INT_MAX);
  int seed = a.geti("seed", 1);
  size_t nalive = 0;
  for (int v = 0; v < g.n; ++v) nalive += g.alive[v];
  for (auto& mp : a.list("mp", "")) {
    MetaPath P = parse_metapath(g, mp);
    SigIndex x;
    configure(x, &g, P, a.has("profile") ? kcap : 0);
    x.with_forest = false;
    Timer t;
    x.build();
    vector<int> anchors = g.vertices_of_type(P.anchor());
    int maxc = 0;
    double sumc = 0;
    for (int v : anchors) {
      maxc = std::max(maxc, x.core[v]);
      sumc += x.core[v];
    }
    Marker mk;
    mk.ensure(g.n);
    mk.next();
    size_t comps = 0;
    vector<int> st;
    for (int v : anchors) {
      if (x.G.adj[v].empty() || mk.test_set(v)) continue;
      ++comps;
      st.assign(1, v);
      while (!st.empty()) {
        int z = st.back();
        st.pop_back();
        for (int y : x.G.adj[z])
          if (!mk.test_set(y)) st.push_back(y);
      }
    }
    out.row(fmt("%s,%s,%zu,%zu,%zu,%zu,%.0f,%zu,%d,%.0f,%zu,%zu,stats,0,0,static,%d", name.c_str(),
                mp.c_str(), nalive, g.m, anchors.size(), x.pr.entries(), x.pr.pair_work(), x.G.m,
                maxc, sumc, x.profile_runs(), comps, seed));
    fprintf(stderr, "[stats] %s %s done in %.2fs\n", name.c_str(), mp.c_str(), t.sec());
  }
}

// ------------------------------------------------------------------ census
static void run_census(const HIN& g, const string& name, const Args& a) {
  Csv out(a.get("out"),
          "dataset,metapath,hops,anchors,B_P_entries,pair_work,E_P,max_core,t_sec,ops,batch,nb,"
          "mode,seed");
  const int H = a.geti("hmax", 2);
  const int seed = a.geti("seed", 1);
  const double lim = a.getd("mat_limit", 1e8);
  const double elim = a.getd("entry_limit", 1e9);
  const int T = (int)g.tname.size();
  vector<vector<char>> sch(T, vector<char>(T, 0));
  vector<size_t> tcount(T, 0);
  for (int v = 0; v < g.n; ++v) {
    if (!g.alive[v]) continue;
    ++tcount[g.type[v]];
    for (int u : g.adj[v]) sch[g.type[v]][g.type[u]] = 1;
  }
  vector<vector<int>> halves;
  std::function<void(vector<int>&)> rec = [&](vector<int>& path) {
    if (path.size() > 1) halves.push_back(path);
    if ((int)path.size() == H + 1) return;
    for (int t = 0; t < T; ++t)
      if (sch[path.back()][t]) {
        path.push_back(t);
        rec(path);
        path.pop_back();
      }
  };
  for (int t0 = 0; t0 < T; ++t0) {
    if (!tcount[t0]) continue;
    vector<int> path{t0};
    rec(path);
  }
  for (auto& half : halves) {
    MetaPath P;
    P.t = half;
    for (int i = (int)half.size() - 2; i >= 0; --i) P.t.push_back(half[i]);
    for (size_t i = 0; i < P.t.size(); ++i) P.name += (i ? "-" : "") + g.tname[P.t[i]];
    Timer t;
    vector<int> anchors = g.vertices_of_type(P.anchor());
    Projection pr;
    pr.init(&g, P);
    vector<int> rbuf;
    vector<uint32_t> acnt(g.n, 0);
    double entries = 0;
    bool over = false;
    for (int u : anchors) {
      pr.forward(u, rbuf);
      entries += rbuf.size();
      for (int x : rbuf) acnt[x]++;
      if (entries > elim) {
        over = true;
        break;
      }
    }
    double pw = 0;
    for (uint32_t c : acnt) pw += double(c) * c;
    vector<uint32_t>().swap(acnt);
    long long ep = -1;
    int maxc = -1;
    if (over) {
      out.row(fmt("%s,%s,%d,%zu,>%.0f,>%.0f,-1,-1,%.2f,census,0,0,census,%d", name.c_str(),
                  P.name.c_str(), P.h(), anchors.size(), elim, pw, t.sec(), seed));
      continue;
    }
    if (pw <= lim) {
      pr.build_all(anchors);
      PGraph G;
      materialize(pr, anchors, G);
      vector<int> core;
      core_decomp(G, anchors, core);
      ep = (long long)G.m;
      maxc = 0;
      for (int v : anchors) maxc = std::max(maxc, core[v]);
    }
    out.row(fmt("%s,%s,%d,%zu,%.0f,%.0f,%lld,%d,%.2f,census,0,0,census,%d", name.c_str(),
                P.name.c_str(), P.h(), anchors.size(), entries, pw, ep, maxc, t.sec(), seed));
  }
}

// ------------------------------------------------------------------- build
static void run_build(const HIN& g, const string& name, const Args& a) {
  Csv out(a.get("out"),
          "dataset,metapath,kcap,t_proj,t_mat,t_core,t_sigma,t_forest,t_total,t_forest_peel,levels,"
          "forest_nodes,sigma_entries,profile_runs,hsci_MB,hscci_MB,EP_MB,peak_MB,ops,batch,nb,"
          "mode,seed");
  int kcap = a.geti("kcap", INT_MAX);
  int seed = a.geti("seed", 1);
  double peel_budget = a.getd("peel_budget", 3600);
  string bmode = kcap == INT_MAX ? "full" : fmt("kcap%d", kcap);
  for (auto& mp : a.list("mp", "")) {
    MetaPath P = parse_metapath(g, mp);
    SigIndex x;
    configure(x, &g, P, kcap);
    x.build();
    size_t nodes = 0;
    vector<int> cnt;
    for (auto& Fk : x.F) {
      nodes += Fk.nalive;
      cnt.push_back(Fk.nalive);
    }
    size_t hsci = x.hsci_bytes(), hscci = x.hscci_bytes(), ep = x.projected_graph_bytes();
    double t_peel = 0;
    if (a.has("peel")) {
      int K = x.levels();
      vector<vector<int>> mem(K + 1);
      for (int v = 0; v < (int)x.sig.size(); ++v)
        for (int k = 1; k <= (int)x.sig[v].size(); ++k) mem[k].push_back(v);
      Timer tp;
      bool done = true;
      for (int k = 1; k <= K; ++k) {
        if (tp.sec() > peel_budget) {
          done = false;
          fprintf(stderr, "[build] %s %s: peel stopped at level %d/%d after %.0fs\n", name.c_str(),
                  mp.c_str(), k, K, tp.sec());
          break;
        }
        x.build_forest_peel(k, mem[k]);
        if (x.F[k - 1].nalive != cnt[k - 1])
          fprintf(stderr, "[build] WARNING peel/union-find node counts differ at k=%d\n", k);
      }
      t_peel = done ? tp.sec() : -tp.sec();
    }
    out.row(fmt("%s,%s,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%zu,%zu,%zu,%.3f,%.3f,%.3f,%.1f,"
                "build,0,0,%s,%d",
                name.c_str(), mp.c_str(), kcap == INT_MAX ? -1 : kcap, x.bs.t_proj, x.bs.t_mat,
                x.bs.t_core, x.bs.t_sigma, x.bs.t_forest, x.bs.total(), t_peel, x.levels(), nodes,
                x.sigma_entries(), x.profile_runs(), MB(hsci), MB(hscci), MB(ep),
                rusage_peak_mb(), bmode.c_str(), seed));
    fprintf(stderr, "[build] %s %s total %.2fs (forest %.3fs, peel %.3fs)\n", name.c_str(),
            mp.c_str(), x.bs.total(), x.bs.t_forest, t_peel);
  }
}

// ------------------------------------------------------------------- query
static void run_query(const HIN& g, const string& name, const Args& a) {
  Csv out(a.get("out"),
          "dataset,metapath,k,nq,HSCI_ms,HSCCI_F_ms,HSCCI_M_ms,HSCQ_ms,HSCAQ_ms,Basic_ms,nq_HSCQ,"
          "nq_HSCAQ,nq_Basic,avg_size,avg_f,mismatch,ops,batch,nb,mode,seed");
  int kcap = a.geti("kcap", INT_MAX), nq = a.geti("nq", 100);
  int nq_online = a.geti("nq_online", nq), nq_basic = a.geti("nq_basic", 0);
  int seed = a.geti("seed", 1);
  double budget = a.getd("budget", 600);
  vector<int> ks;
  for (auto& s : a.list("ks", "4,8,16,32,64")) ks.push_back(atoi(s.c_str()));
  for (auto& mp : a.list("mp", "")) {
    MetaPath P = parse_metapath(g, mp);
    SigIndex x;
    configure(x, &g, P, kcap);
    x.build();
    for (int k : ks) {
      vector<int> qs = sample_queries(g, x, k, nq);
      if (qs.empty()) {
        out.row(fmt("%s,%s,%d,0,,,,,,,,,,,,,query,0,0,query,%d", name.c_str(), mp.c_str(), k, seed));
        continue;
      }
      int n = (int)qs.size();
      vector<int> res;
      double sz = 0, fsum = 0;
      Timer t;
      for (int q : qs) {
        x.query(q, k, res);
        sz += res.size();
      }
      double t_hsci = t.ms() / n;
      for (int q : qs) fsum += x.s(q, k);
      t.reset();
      for (int q : qs) x.query_compact(q, k, res, true);
      double t_cf = t.ms() / n;
      t.reset();
      for (int q : qs) x.query_compact(q, k, res, false);
      double t_cm = t.ms() / n;
      auto run_online = [&](int which, int limit, int& done) {
        LocalSearch ls;
        if (which < 2) ls.init(&g, P, which == 1);
        Timer tt;
        done = 0;
        for (int i = 0; i < std::min(limit, n); ++i) {
          if (tt.sec() > budget) break;
          if (which == 0) ls.hscq(qs[i], k, res);
          else if (which == 1) ls.hscaq(qs[i], k, res);
          else hsc_basic(g, P, qs[i], k, res);
          ++done;
        }
        return done ? tt.ms() / done : -1.0;
      };
      int d_q = 0, d_aq = 0, d_b = 0;
      double t_q = run_online(0, nq_online, d_q);
      double t_aq = run_online(1, nq_online, d_aq);
      double t_b = nq_basic > 0 ? run_online(2, nq_basic, d_b) : -1.0;
      int mismatch = 0;
      vector<int> ref, got;
      LocalSearch l0, l1;
      l0.init(&g, P, false);
      l1.init(&g, P, true);
      for (int i = 0; i < std::min(n, 20); ++i) {
        x.query(qs[i], k, ref);
        std::sort(ref.begin(), ref.end());
        x.query_compact(qs[i], k, got, true);
        std::sort(got.begin(), got.end());
        mismatch += got != ref;
        if (i < std::min(5, d_q)) {
          l0.hscq(qs[i], k, got);
          std::sort(got.begin(), got.end());
          mismatch += got != ref;
        }
        if (i < std::min(5, d_aq)) {
          l1.hscaq(qs[i], k, got);
          std::sort(got.begin(), got.end());
          mismatch += got != ref;
        }
        if (i < std::min(2, d_b)) {
          hsc_basic(g, P, qs[i], k, got);
          std::sort(got.begin(), got.end());
          mismatch += got != ref;
        }
      }
      auto num = [](double v) { return v < 0 ? string("") : fmt("%.4f", v); };
      out.row(fmt("%s,%s,%d,%d,%.5f,%.5f,%.5f,%s,%s,%s,%d,%d,%d,%.2f,%.4f,%d,query,0,0,query,%d",
                  name.c_str(), mp.c_str(), k, n, t_hsci, t_cf, t_cm, num(t_q).c_str(),
                  num(t_aq).c_str(), num(t_b).c_str(), d_q, d_aq, d_b, sz / n, fsum / n, mismatch,
                  seed));
      fprintf(stderr, "[query] %s %s k=%d: HSCI %.4fms HSCQ %.2fms HSCAQ %.2fms Basic %.1fms\n",
              name.c_str(), mp.c_str(), k, t_hsci, t_q, t_aq, t_b);
    }
  }
}

// --------------------------------------------------------------- effectiveness
struct CommStats {
  double size = 0, minw = 0, meanw = 0, medw = 0, above = 0, ideg = 0;
};

static CommStats comm_stats(const SigIndex& x, const vector<int>& C, double gmed, Marker& mk) {
  CommStats s;
  if (C.empty()) return s;
  vector<double> ws;
  ws.reserve(C.size());
  mk.next();
  for (int v : C) {
    ws.push_back(x.w[v]);
    mk.set(v);
  }
  double sum = 0, mn = INF, ab = 0;
  for (double w : ws) {
    sum += w;
    mn = std::min(mn, w);
    ab += w > gmed;
  }
  std::nth_element(ws.begin(), ws.begin() + ws.size() / 2, ws.end());
  double deg = 0;
  for (int v : C)
    for (int y : x.G.adj[v]) deg += mk.test(y);
  s.size = C.size();
  s.minw = mn;
  s.meanw = sum / C.size();
  s.medw = ws[ws.size() / 2];
  s.above = ab / C.size();
  s.ideg = deg / C.size();
  return s;
}

struct ExtCommStats {
  double size = 0, minw = 0, meanw = 0, medw = 0, above = 0;
  double avg_deg = 0, density = 0, conductance = 0, approx_diam = 0, jac_csh = 0;
  bool has_labels = false;
  double labeled_frac = 0, entropy = 0, maj_frac = 0;
};

static int approx_diameter_2bfs(const PGraph& G, const vector<int>& C, Marker& mk_in,
                                vector<int>& dist) {
  if (C.size() <= 1) return 0;
  mk_in.next();
  for (int v : C) mk_in.set(v);
  auto bfs = [&](int src, int& far_v) -> int {
    for (int v : C) dist[v] = -1;
    vector<int> q;
    q.reserve(C.size());
    q.push_back(src);
    dist[src] = 0;
    far_v = src;
    int maxd = 0;
    for (size_t i = 0; i < q.size(); ++i) {
      int u = q[i];
      int du = dist[u];
      if (du > maxd) {
        maxd = du;
        far_v = u;
      }
      for (int y : G.adj[u])
        if (mk_in.test(y) && dist[y] < 0) {
          dist[y] = du + 1;
          q.push_back(y);
        }
    }
    return maxd;
  };
  int u1 = C[0], u2 = C[0];
  int d1 = bfs(C[0], u1);
  int d2 = bfs(u1, u2);
  return std::max(d1, d2);
}

static ExtCommStats ext_comm_stats(const SigIndex& x, const vector<int>& C_sorted,
                                   const vector<int>& C_csh_sorted, double gmed,
                                   const vector<int>& labels, Marker& mk, Marker& mk2,
                                   vector<int>& dist_buf) {
  ExtCommStats s;
  if (C_sorted.empty()) return s;
  const size_t sz = C_sorted.size();
  vector<double> ws;
  ws.reserve(sz);
  mk.next();
  for (int v : C_sorted) {
    ws.push_back(x.w[v]);
    mk.set(v);
  }
  double sum = 0, mn = INF, ab = 0;
  for (double w : ws) {
    sum += w;
    mn = std::min(mn, w);
    ab += w > gmed;
  }
  std::nth_element(ws.begin(), ws.begin() + ws.size() / 2, ws.end());
  size_t two_m_in = 0, cut = 0;
  for (int v : C_sorted) {
    for (int y : x.G.adj[v]) {
      if (mk.test(y)) ++two_m_in;
      else ++cut;
    }
  }
  size_t vol = two_m_in + cut;
  size_t total_vol = 2 * x.G.m;
  size_t comp_vol = total_vol >= vol ? (total_vol - vol) : 0;
  size_t denom = std::min(vol, comp_vol);

  s.size = (double)sz;
  s.minw = mn;
  s.meanw = sum / sz;
  s.medw = ws[ws.size() / 2];
  s.above = ab / sz;
  s.avg_deg = (double)two_m_in / (double)sz;
  s.density = sz > 1 ? (double)two_m_in / ((double)sz * (double)(sz - 1)) : 0.0;
  s.conductance = denom > 0 ? (double)cut / (double)denom : 0.0;
  s.approx_diam = (double)approx_diameter_2bfs(x.G, C_sorted, mk2, dist_buf);
  s.jac_csh = C_csh_sorted.empty() ? 0.0 : jaccard(C_sorted, C_csh_sorted);

  if (!labels.empty()) {
    std::unordered_map<int, int> cnt;
    int nlab = 0, maxc = 0;
    for (int v : C_sorted) {
      if (v >= 0 && v < (int)labels.size() && labels[v] >= 0) {
        int c = ++cnt[labels[v]];
        if (c > maxc) maxc = c;
        ++nlab;
      }
    }
    s.labeled_frac = (double)nlab / (double)sz;
    if (nlab > 0) {
      s.has_labels = true;
      double ent = 0;
      for (auto& [lab, c] : cnt) {
        double p = (double)c / (double)nlab;
        if (p > 0) ent -= p * std::log(p);
      }
      s.entropy = ent;
      s.maj_frac = (double)maxc / (double)nlab;
    }
  }
  return s;
}

// Explicit TH baseline on G_P[w >= w(q)]: connected (k,P)-core containing q.
// By monotonicity of k-core peeling, v is in k-core(G_P[w >= theta]) iff sigma_k(v) >= theta.
static void query_th(const SigIndex& x, int q, int k, Marker& mk, vector<int>& out) {
  out.clear();
  double wq = x.w[q];
  if (x.s(q, k) < wq) return;  // q is not in k-core(G_P[w >= w(q)])
  mk.next();
  mk.set(q);
  out.push_back(q);
  for (size_t i = 0; i < out.size(); ++i) {
    int z = out[i];
    for (int y : x.G.adj[z])
      if (!mk.test(y) && x.s(y, k) >= wq) {
        mk.set(y);
        out.push_back(y);
      }
  }
}

static void run_effect2(const HIN& g, const string& name, const Args& a) {
  Csv out(a.get("out"),
          "dataset,metapath,ops,batch,nb,mode,seed,k,nq,n_valid,nonempty_frac,topr_query_cov,"
          "avg_size,avg_size_all,size_p50,size_p90,size_max,pop_size_p50,pop_size_p90,"
          "pop_size_max,avg_min_w,avg_mean_w,avg_median_w,avg_frac_above_global_median,avg_deg,"
          "density,conductance,approx_diam,jaccard_csh,n_labeled_comms,avg_labeled_frac,"
          "label_entropy,label_maj_frac");
  int kcap = a.geti("kcap", 64), nq = a.geti("nq", 200), seed = a.geti("seed", 1);
  vector<int> ks, rs;
  for (auto& s : a.list("ks", "4,8,16,32,64")) ks.push_back(atoi(s.c_str()));
  for (auto& s : a.list("r", "1,10,100")) rs.push_back(atoi(s.c_str()));

  vector<int> labels;
  if (a.has("labels")) {
    labels.assign(g.n, -1);
    std::ifstream lf(a.get("labels"));
    if (!lf) {
      fprintf(stderr, "cannot open --labels %s\n", a.get("labels").c_str());
      exit(1);
    }
    int vid, lid;
    size_t loaded = 0;
    while (lf >> vid >> lid) {
      if (vid >= 0 && vid < g.n) {
        labels[vid] = lid;
        ++loaded;
      }
    }
    fprintf(stderr, "[effect2] loaded %zu vertex labels from %s\n", loaded,
            a.get("labels").c_str());
  }

  for (auto& mp : a.list("mp", "")) {
    MetaPath P = parse_metapath(g, mp);
    SigIndex x;
    configure(x, &g, P, kcap);
    x.build();
    vector<int> anchors = g.vertices_of_type(P.anchor());
    vector<double> aw;
    for (int v : anchors) aw.push_back(x.w[v]);
    std::nth_element(aw.begin(), aw.begin() + aw.size() / 2, aw.end());
    double gmed = aw.empty() ? 0 : aw[aw.size() / 2];

    Marker mk, mk2, mk_th;
    mk.ensure(g.n);
    mk2.ensure(g.n);
    mk_th.ensure(g.n);
    vector<int> dist_buf(g.n, -1);

    for (int k : ks) {
      if (k > x.levels()) continue;
      vector<int> qs = sample_queries(g, x, k, nq);
      if (qs.empty()) continue;
      const int n = (int)qs.size();

      // Population HSC size distribution across ALL anchors with core >= k
      const Forest& Fk = x.F[k - 1];
      vector<int> sub_sz(Fk.nodes.size(), 0);
      std::function<int(int)> calc_sub = [&](int u) -> int {
        int s = (int)Fk.nodes[u].own.size();
        for (int c : Fk.nodes[u].kids) s += calc_sub(c);
        sub_sz[u] = s;
        return s;
      };
      for (int i = 0; i < (int)Fk.nodes.size(); ++i)
        if (Fk.nodes[i].alive && Fk.nodes[i].parent == -1) calc_sub(i);
      vector<double> pop_sizes;
      for (int v : anchors)
        if (x.core[v] >= k && k <= (int)x.nodeOf[v].size() && x.nodeOf[v][k - 1] >= 0)
          pop_sizes.push_back((double)sub_sz[x.nodeOf[v][k - 1]]);
      std::sort(pop_sizes.begin(), pop_sizes.end());
      double pop_p50 = pct_sorted(pop_sizes, 0.50);
      double pop_p90 = pct_sorted(pop_sizes, 0.90);
      double pop_max = pop_sizes.empty() ? 0.0 : pop_sizes.back();

      // Precompute (k,P)-core components (CSH)
      vector<int> comp(g.n, -1);
      vector<vector<int>> comps;
      for (int v : anchors) {
        if (x.core[v] < k || comp[v] >= 0) continue;
        int id = (int)comps.size();
        comps.emplace_back();
        auto& C = comps.back();
        C.push_back(v);
        comp[v] = id;
        for (size_t i = 0; i < C.size(); ++i)
          for (int y : x.G.adj[C[i]])
            if (x.core[y] >= k && comp[y] < 0) {
              comp[y] = id;
              C.push_back(y);
            }
        std::sort(C.begin(), C.end());
      }
      std::unordered_map<int, ExtCommStats> csh_cache;

      struct Agg {
        int total_q = 0, valid = 0, nlab = 0;
        double sum_size_all = 0;
        vector<double> sizes;
        ExtCommStats sum;
        double topr_cov = -1.0;
        void add(const ExtCommStats& s, bool non_empty) {
          ++total_q;
          if (!non_empty) return;
          ++valid;
          sum_size_all += s.size;
          sizes.push_back(s.size);
          sum.size += s.size;
          sum.minw += s.minw;
          sum.meanw += s.meanw;
          sum.medw += s.medw;
          sum.above += s.above;
          sum.avg_deg += s.avg_deg;
          sum.density += s.density;
          sum.conductance += s.conductance;
          sum.approx_diam += s.approx_diam;
          sum.jac_csh += s.jac_csh;
          sum.labeled_frac += s.labeled_frac;
          if (s.has_labels) {
            ++nlab;
            sum.entropy += s.entropy;
            sum.maj_frac += s.maj_frac;
          }
        }
      };

      Agg agg_hsc, agg_csh, agg_th;
      vector<int> res, res_th;
      for (int q : qs) {
        const vector<int>& Ccsh = comps[comp[q]];
        auto it = csh_cache.find(comp[q]);
        if (it == csh_cache.end()) {
          it = csh_cache
                   .emplace(comp[q],
                            ext_comm_stats(x, Ccsh, Ccsh, gmed, labels, mk, mk2, dist_buf))
                   .first;
        }
        agg_csh.add(it->second, true);

        x.query(q, k, res);
        std::sort(res.begin(), res.end());
        agg_hsc.add(ext_comm_stats(x, res, Ccsh, gmed, labels, mk, mk2, dist_buf), !res.empty());

        query_th(x, q, k, mk_th, res_th);
        std::sort(res_th.begin(), res_th.end());
        if (res_th.empty()) agg_th.add(ExtCommStats(), false);
        else agg_th.add(ext_comm_stats(x, res_th, Ccsh, gmed, labels, mk, mk2, dist_buf), true);
      }

      auto emit = [&](const string& mode_name, Agg& ag) {
        std::sort(ag.sizes.begin(), ag.sizes.end());
        double sp50 = pct_sorted(ag.sizes, 0.50);
        double sp90 = pct_sorted(ag.sizes, 0.90);
        double smax = ag.sizes.empty() ? 0.0 : ag.sizes.back();
        double ne_frac = ag.total_q > 0 ? (double)ag.valid / (double)ag.total_q : 0.0;
        string cov_s = ag.topr_cov >= 0 ? fmt("%.4f", ag.topr_cov) : "";
        if (ag.valid == 0) {
          out.row(fmt("%s,%s,effect2,0,0,%s,%d,%d,%d,0,0.0000,%s,0,0,0,0,0,%.1f,%.1f,%.0f,,,,,,,,,,"
                      "0,,,",
                      name.c_str(), mp.c_str(), mode_name.c_str(), seed, k, ag.total_q,
                      cov_s.c_str(), pop_p50, pop_p90, pop_max));
          return;
        }
        double d = (double)ag.valid;
        string ent_s = ag.nlab > 0 ? fmt("%.4f", ag.sum.entropy / ag.nlab) : "";
        string maj_s = ag.nlab > 0 ? fmt("%.4f", ag.sum.maj_frac / ag.nlab) : "";
        string lfr_s = !labels.empty() ? fmt("%.4f", ag.sum.labeled_frac / d) : "";
        out.row(fmt("%s,%s,effect2,0,0,%s,%d,%d,%d,%d,%.4f,%s,%.3f,%.3f,%.1f,%.1f,%.0f,%.1f,%.1f,"
                    "%.0f,%.4f,%.4f,%.4f,%.4f,%.3f,%.5f,%.5f,%.2f,%.4f,%d,%s,%s,%s",
                    name.c_str(), mp.c_str(), mode_name.c_str(), seed, k, ag.total_q, ag.valid,
                    ne_frac, cov_s.c_str(), ag.sum.size / d,
                    ag.total_q > 0 ? ag.sum_size_all / ag.total_q : 0.0, sp50, sp90, smax,
                    pop_p50, pop_p90, pop_max, ag.sum.minw / d, ag.sum.meanw / d, ag.sum.medw / d,
                    ag.sum.above / d, ag.sum.avg_deg / d, ag.sum.density / d,
                    ag.sum.conductance / d, ag.sum.approx_diam / d, ag.sum.jac_csh / d, ag.nlab,
                    lfr_s.c_str(), ent_s.c_str(), maj_s.c_str()));
      };

      emit("HSC", agg_hsc);
      emit("CSH", agg_csh);
      emit("TH", agg_th);

      // Global top-r k-influential communities
      vector<int> nodes;
      for (int i = 0; i < (int)Fk.nodes.size(); ++i)
        if (Fk.nodes[i].alive) nodes.push_back(i);
      std::sort(nodes.begin(), nodes.end(), [&](int p, int q) {
        return Fk.nodes[p].level > Fk.nodes[q].level ||
               (Fk.nodes[p].level == Fk.nodes[q].level && p < q);
      });
      for (int r : rs) {
        int lim = std::min(r, (int)nodes.size());
        Agg agg_top;
        mk_th.next();
        for (int i = 0; i < lim; ++i) {
          vector<int> C;
          vector<int> st{nodes[i]};
          while (!st.empty()) {
            int z = st.back();
            st.pop_back();
            for (int v : Fk.nodes[z].own) {
              C.push_back(v);
              mk_th.set(v);
            }
            for (int c : Fk.nodes[z].kids) st.push_back(c);
          }
          std::sort(C.begin(), C.end());
          const vector<int>& Ccsh = (!C.empty() && comp[C[0]] >= 0) ? comps[comp[C[0]]] : C;
          agg_top.add(ext_comm_stats(x, C, Ccsh, gmed, labels, mk, mk2, dist_buf), !C.empty());
        }
        double cov = 0;
        for (int q : qs) cov += mk_th.test(q);
        agg_top.topr_cov = cov / n;
        emit(fmt("TopR-%d", r), agg_top);
      }
      fprintf(stderr, "[effect2] %s %s k=%d done (HSC p50=%.1f p90=%.1f max=%.0f, TH valid=%d/%d)\n",
              name.c_str(), mp.c_str(), k, pct_sorted(agg_hsc.sizes, 0.50),
              pct_sorted(agg_hsc.sizes, 0.90),
              agg_hsc.sizes.empty() ? 0.0 : agg_hsc.sizes.back(), agg_th.valid, n);
    }
  }
}

static void run_effect(const HIN& g, const string& name, const Args& a) {
  if (a.has("effect2")) {
    run_effect2(g, name, a);
    return;
  }
  Csv out(a.get("out"),
          "dataset,metapath,k,nq,model,avg_size,avg_min_w,avg_mean_w,avg_median_w,"
          "avg_frac_above_global_median,avg_internal_degree,ops,batch,nb,mode,seed");
  int kcap = a.geti("kcap", INT_MAX), nq = a.geti("nq", 200), seed = a.geti("seed", 1);
  vector<int> ks, rs;
  for (auto& s : a.list("ks", "4,8,16,32")) ks.push_back(atoi(s.c_str()));
  for (auto& s : a.list("r", "1,10,100")) rs.push_back(atoi(s.c_str()));
  for (auto& mp : a.list("mp", "")) {
    MetaPath P = parse_metapath(g, mp);
    SigIndex x;
    configure(x, &g, P, kcap);
    x.build();
    vector<int> anchors = g.vertices_of_type(P.anchor());
    vector<double> aw;
    for (int v : anchors) aw.push_back(x.w[v]);
    std::nth_element(aw.begin(), aw.begin() + aw.size() / 2, aw.end());
    double gmed = aw.empty() ? 0 : aw[aw.size() / 2];
    Marker mk;
    mk.ensure(g.n);
    for (int k : ks) {
      if (k > x.levels()) continue;
      vector<int> qs = sample_queries(g, x, k, nq);
      if (qs.empty()) continue;
      int n = (int)qs.size();
      vector<int> comp(g.n, -1);
      vector<vector<int>> comps;
      for (int v : anchors) {
        if (x.core[v] < k || comp[v] >= 0) continue;
        int id = (int)comps.size();
        comps.emplace_back();
        auto& C = comps.back();
        C.push_back(v);
        comp[v] = id;
        for (size_t i = 0; i < C.size(); ++i)
          for (int y : x.G.adj[C[i]])
            if (x.core[y] >= k && comp[y] < 0) {
              comp[y] = id;
              C.push_back(y);
            }
      }
      std::unordered_map<int, CommStats> cache;
      CommStats hs, cs;
      vector<int> res;
      for (int q : qs) {
        x.query(q, k, res);
        CommStats s = comm_stats(x, res, gmed, mk);
        hs.size += s.size, hs.minw += s.minw, hs.meanw += s.meanw, hs.medw += s.medw,
            hs.above += s.above, hs.ideg += s.ideg;
        int id = comp[q];
        auto it = cache.find(id);
        if (it == cache.end()) it = cache.emplace(id, comm_stats(x, comps[id], gmed, mk)).first;
        const CommStats& c = it->second;
        cs.size += c.size, cs.minw += c.minw, cs.meanw += c.meanw, cs.medw += c.medw,
            cs.above += c.above, cs.ideg += c.ideg;
      }
      auto emit = [&](const char* model, const CommStats& s) {
        out.row(fmt("%s,%s,%d,%d,%s,%.3f,%.4f,%.4f,%.4f,%.4f,%.3f,effect,0,0,%s,%d", name.c_str(),
                    mp.c_str(), k, n, model, s.size / n, s.minw / n, s.meanw / n, s.medw / n,
                    s.above / n, s.ideg / n, model, seed));
      };
      emit("HSC", hs);
      emit("CSH-core", cs);
      const Forest& Fk = x.F[k - 1];
      vector<int> nodes;
      for (int i = 0; i < (int)Fk.nodes.size(); ++i)
        if (Fk.nodes[i].alive) nodes.push_back(i);
      std::sort(nodes.begin(), nodes.end(), [&](int p, int q) {
        return Fk.nodes[p].level > Fk.nodes[q].level ||
               (Fk.nodes[p].level == Fk.nodes[q].level && p < q);
      });
      for (int r : rs) {
        mk.next();
        for (int i = 0; i < std::min(r, (int)nodes.size()); ++i) {
          vector<int> st{nodes[i]};
          while (!st.empty()) {
            int z = st.back();
            st.pop_back();
            for (int v : Fk.nodes[z].own) mk.set(v);
            for (int c : Fk.nodes[z].kids) st.push_back(c);
          }
        }
        double cov = 0;
        for (int q : qs) cov += mk.test(q);
        string mname = fmt("TopR-IC(r=%d)-coverage", r);
        out.row(fmt("%s,%s,%d,%d,%s,%.4f,,,,,,effect,0,0,%s,%d", name.c_str(), mp.c_str(), k, n,
                    mname.c_str(), cov / n, mname.c_str(), seed));
      }
    }
  }
}

// -------------------------------------------------------------- update streams
struct UpdateGen {
  HIN& g;
  vector<pair<int, int>> rels;
  vector<int> atypes, arel;
  vector<vector<int>> byType;
  double wstd = 1;
  bool tiebreak = false;
  vector<double> base_w;
  UpdateGen(HIN& gg, const vector<MetaPath>& Ps, bool tb = false,
            const vector<double>* bw = nullptr)
      : g(gg), tiebreak(tb) {
    if (bw) base_w = *bw;
    else base_w = g.w;
    std::set<pair<int, int>> rs;
    for (auto& P : Ps) {
      for (int i = 1; i <= P.h(); ++i) rs.insert({P.t[i - 1], P.t[i]});
      if (std::find(atypes.begin(), atypes.end(), P.anchor()) == atypes.end()) {
        atypes.push_back(P.anchor());
        arel.push_back(P.t[1]);
      }
    }
    rels.assign(rs.begin(), rs.end());
    byType.assign(g.tname.size(), {});
    for (int v = 0; v < g.n; ++v)
      if (g.alive[v]) byType[g.type[v]].push_back(v);
    double s = 0, s2 = 0, c = 0;
    for (int t : atypes)
      for (int v : byType[t]) {
        s += g.w[v];
        s2 += g.w[v] * g.w[v];
        ++c;
      }
    if (c > 1) wstd = std::sqrt(std::max(0.0, s2 / c - (s / c) * (s / c)));
    if (!(wstd > 0)) wstd = 1;
  }
  int rand_of_type(int t, int nt = -1) {
    auto& L = byType[t];
    if (L.empty()) return -1;
    for (int tries = 0; tries < 200; ++tries) {
      int v = L[irand((int)L.size())];
      if (!g.alive[v]) continue;
      if (nt >= 0) {
        auto [b, e] = g.range_t(v, nt);
        if (b == e) continue;
      }
      return v;
    }
    return -1;
  }
  int biased(int t1, int t2) {
    int x = rand_of_type(t1, t2);
    if (x < 0) return -1;
    auto [b, e] = g.range_t(x, t2);
    return g.adj[x][b + irand(e - b)];
  }
  bool op(const string& kind, ChangeSet& cs) {
    if (kind == "ins") {
      auto [t1, t2] = rels[irand((int)rels.size())];
      int u = rand_of_type(t1), v = biased(t1, t2);
      if (u < 0 || v < 0 || !g.add_edge(u, v)) return false;
      cs.edges.push_back({u, v});
      return true;
    }
    if (kind == "del") {
      auto [t1, t2] = rels[irand((int)rels.size())];
      int u = rand_of_type(t1, t2);
      if (u < 0) return false;
      auto [b, e] = g.range_t(u, t2);
      int v = g.adj[u][b + irand(e - b)];
      g.remove_edge(u, v);
      cs.edges.push_back({u, v});
      return true;
    }
    if (kind == "wgt") {
      int v = rand_of_type(atypes[irand((int)atypes.size())]);
      if (v < 0) return false;
      double nw = g.w[v] + (urand() - 0.5) * wstd;
      cs.wchg.push_back({v, g.w[v], nw});
      g.w[v] = nw;
      return true;
    }
    if (kind == "vins") {
      int ti = irand((int)atypes.size());
      int t0 = atypes[ti], t1 = arel[ti];
      int proto = rand_of_type(t0, t1), wsrc = rand_of_type(t0);
      if (proto < 0 || wsrc < 0) return false;
      auto [b, e] = g.range_t(proto, t1);
      int d = e - b;
      int next_id = g.n;
      double bw = wsrc < (int)base_w.size() ? base_w[wsrc] : g.w[wsrc];
      base_w.push_back(bw);
      double vw = tiebreak ? (bw + 1e-9 * next_id) : g.w[wsrc];
      int v = g.add_vertex(t0, vw);
      byType[t0].push_back(v);
      cs.new_vertices.push_back(v);
      for (int i = 0; i < d; ++i) {
        int u = biased(t0, t1);
        if (u >= 0 && g.add_edge(v, u)) cs.edges.push_back({v, u});
      }
      return true;
    }
    if (kind == "vdel") {
      int v = rand_of_type(atypes[irand((int)atypes.size())]);
      if (v < 0) return false;
      for (auto e : g.remove_vertex(v)) cs.edges.push_back(e);
      cs.del_vertices.push_back(v);
      return true;
    }
    fprintf(stderr, "unknown --ops %s\n", kind.c_str());
    exit(1);
  }
  ChangeSet batch(const string& kind, int B) {
    ChangeSet cs;
    int made = 0, att = 0;
    while (made < B && att < 50 * B + 100) {
      ++att;
      string k = kind;
      if (kind == "mix") {
        double r = urand();
        k = r < 0.35 ? "ins" : r < 0.70 ? "del" : r < 0.90 ? "wgt" : r < 0.95 ? "vins" : "vdel";
      } else if (kind == "smix") {
        double r = urand();
        k = r < 0.45 ? "ins" : r < 0.90 ? "del" : r < 0.95 ? "vins" : "vdel";
      }
      if (op(k, cs)) ++made;
    }
    return cs;
  }
};

// Compares a maintained index with one rebuilt from scratch (including canonical forests).
static int verify_index(const HIN& g, SigIndex& x, size_t& nq_checked, int& cf_diff_out) {
  SigIndex ref;
  configure(ref, &g, x.P, x.Kcap);
  ref.with_forest = x.with_forest;
  ref.build();
  int bad = 0;
  cf_diff_out = 0;
  vector<int> anchors = g.vertices_of_type(x.P.anchor());
  for (int v : anchors) {
    bad += x.core[v] != ref.core[v];
    bad += x.sig[v] != ref.sig[v];
    for (int k = 1; k <= (int)ref.sig[v].size() + 1; ++k)
      if (x.s_rl(v, k) != ref.s(v, k)) {
        ++bad;
        break;
      }
  }
  bad += x.G.m != ref.G.m;
  int K = 0;
  for (auto& sv : ref.sig) K = std::max(K, (int)sv.size());
  if (x.with_forest) {
    bad += x.levels() != ref.levels();
    cf_diff_out = compare_canonical_forests(x, ref);
    bad += cf_diff_out;
  }
  vector<int> r1, r2;
  for (int k = 1; k <= std::min(K, 8); ++k) {
    vector<int> qs = sample_queries(g, ref, k, 50);
    for (int q : qs) {
      if (x.with_forest && x.levels() == ref.levels()) x.query(q, k, r1);
      else x.query_compact(q, k, r1, true);
      if (ref.with_forest) ref.query(q, k, r2);
      else ref.query_compact(q, k, r2, false);
      std::sort(r1.begin(), r1.end());
      std::sort(r2.begin(), r2.end());
      bad += r1 != r2;
      ++nq_checked;
    }
  }
  return bad;
}

static void write_init_and_map(const string& prefix, const vector<int>& all_anchors,
                               const vector<int>& aid, const vector<double>& init_w,
                               const PGraph& G) {
  {
    FILE* fm = fopen((prefix + ".map").c_str(), "w");
    if (!fm) {
      fprintf(stderr, "cannot open %s.map\n", prefix.c_str());
      exit(1);
    }
    for (size_t i = 0; i < all_anchors.size(); ++i)
      fprintf(fm, "%zu %d\n", i, all_anchors[i]);
    fclose(fm);
  }
  {
    FILE* fi = fopen((prefix + ".init").c_str(), "w");
    if (!fi) {
      fprintf(stderr, "cannot open %s.init\n", prefix.c_str());
      exit(1);
    }
    fprintf(fi, "%zu %zu\n", all_anchors.size(), G.m);
    for (int u : all_anchors) {
      if (u >= (int)G.adj.size()) continue;
      int au = aid[u];
      for (int v : G.adj[u]) {
        int av = aid[v];
        if (au < av) fprintf(fi, "%d %d\n", au, av);
      }
    }
    for (size_t i = 0; i < init_w.size(); ++i)
      fprintf(fi, "%s%.17g", i ? " " : "", init_w[i]);
    fprintf(fi, "\n");
    fclose(fi);
  }
}

static string maint_header(bool has_sens) {
  string h =
      "dataset,metapath,ops,batch,nb,mode,seed,avg_batch_ms,p50_ms,p95_ms,max_ms,peak_rss_mb,"
      "t_delta_ms,t_core_ms,t_sigma_ms,t_forest_ms,affected_anchors,dE_ins,dE_del,region,loose,"
      "dirty_nodes,sigma_changes,hin_changes_per_batch,lv_repaired,lv_rebuilt,lv_fallback,"
      "down_dec_max,down_dec_avg,up_band_avg,up_band_max,levels_touched_avg,levels_touched_max,"
      "levels_changed_avg,levels_changed_max,pred_triggers,pred_worthwhile";
  if (has_sens) h += ",param_name,param_val";
  return h;
}

static void run_maint(const HIN& g0, const vector<double>& base_w0, const string& name,
                      const Args& a) {
  const bool has_sens = a.has("sens_param");
  const string sens_tail =
      has_sens ? fmt(",%s,%s", a.get("sens_param").c_str(), a.get("sens_val").c_str()) : "";
  Csv out(a.get("out"), maint_header(has_sens));
  vector<string> mps = a.list("mp", "");
  if (mps.size() != 1) {
    fprintf(stderr, "maint needs exactly one --mp\n");
    exit(1);
  }
  const string ops = a.get("ops", "mix");
  const int B = a.geti("batch", 1), nb = a.geti("nb", 20), kcap = a.geti("kcap", INT_MAX);
  const int every = std::max(1, a.geti("rebuild_every", std::max(1, nb / 3)));
  const uint64_t seed = a.geti("seed", 1);
  const bool tiebreak = a.has("tiebreak");
  const bool check_pred = a.has("check_pred");
  const string dump_prefix = a.get("dump_delta", "");
  const string dump_sigma_path = a.get("dump_sigma", "");

  // Pre-simulate stream once if --dump_delta is requested so all future anchors get ids 0..n-1.
  vector<int> all_anchors, aid;
  vector<double> init_w;
  if (!dump_prefix.empty()) {
    HIN g_sim = g0;
    MetaPath P_sim = parse_metapath(g_sim, mps[0]);
    RNG.seed(seed * 7919 + 17);
    UpdateGen ug_sim(g_sim, {P_sim}, tiebreak, &base_w0);
    for (int b = 0; b < nb; ++b) ug_sim.batch(ops, B);
    aid.assign(g_sim.n, -1);
    for (int v = 0; v < g_sim.n; ++v) {
      if (g_sim.type[v] == P_sim.anchor()) {
        aid[v] = (int)all_anchors.size();
        all_anchors.push_back(v);
        init_w.push_back(v < g0.n ? g0.w[v] : g_sim.w[v]);
      }
    }
  }

  bool dumped_once = false;
  for (auto& mode : a.list("modes", "inc,hscci,comp,rebuild")) {
    HIN g = g0;
    MetaPath P = parse_metapath(g, mps[0]);
    RNG.seed(seed * 7919 + 17);
    UpdateGen ug(g, {P}, tiebreak, &base_w0);
    double changes = 0;
    vector<double> btimes;

    if (mode == "rebuild" || mode == "rebuild_c" || mode == "rebuild_idx") {
      SigIndex x_proj;
      if (mode == "rebuild_idx") {
        configure(x_proj, &g, P, 0);
        x_proj.with_forest = false;
        x_proj.build();
        x_proj.Kcap = kcap;
      }
      double tot = 0, sum_core_ms = 0, sum_sig_ms = 0, sum_for_ms = 0;
      int nreb = 0;
      for (int b = 0; b < nb; ++b) {
        ChangeSet cs = ug.batch(ops, B);
        changes +=
            cs.edges.size() + cs.wchg.size() + cs.new_vertices.size() + cs.del_vertices.size();
        if (mode == "rebuild_idx") x_proj.update_proj_only(cs);
        if ((b + 1) % every == 0 || b == nb - 1) {
          if (mode == "rebuild_idx") {
            x_proj.with_forest = true;
            Timer t;
            x_proj.build_from_gp();
            double ms_b = t.ms();
            tot += ms_b;
            btimes.push_back(ms_b);
            sum_core_ms += 1000.0 * x_proj.bs.t_core;
            sum_sig_ms += 1000.0 * x_proj.bs.t_sigma;
            sum_for_ms += 1000.0 * x_proj.bs.t_forest;
          } else {
            Timer t;
            SigIndex x;
            configure(x, &g, P, kcap);
            x.with_forest = mode == "rebuild";
            x.build();
            double ms_b = t.ms();
            tot += ms_b;
            btimes.push_back(ms_b);
          }
          ++nreb;
        }
      }
      std::sort(btimes.begin(), btimes.end());
      double avg_ms = nreb > 0 ? tot / nreb : 0.0;
      double p50 = pct_sorted(btimes, 0.50), p95 = pct_sorted(btimes, 0.95);
      double mx = btimes.empty() ? 0.0 : btimes.back();
      string core_s = (mode == "rebuild_idx" && nreb > 0) ? fmt("%.3f", sum_core_ms / nreb) : "";
      string sig_s = (mode == "rebuild_idx" && nreb > 0) ? fmt("%.3f", sum_sig_ms / nreb) : "";
      string for_s = (mode == "rebuild_idx" && nreb > 0) ? fmt("%.3f", sum_for_ms / nreb) : "";
      out.row(fmt("%s,%s,%s,%d,%d,%s,%llu,%.3f,%.3f,%.3f,%.3f,%.1f,,%s,%s,%s,,,,,,,,%.1f,,,,,,,,,,"
                  ",%s",
                  name.c_str(), mps[0].c_str(), ops.c_str(), B, nb, mode.c_str(),
                  (unsigned long long)seed, avg_ms, p50, p95, mx, rusage_peak_mb(), core_s.c_str(),
                  sig_s.c_str(), for_s.c_str(), nb > 0 ? changes / nb : 0.0, sens_tail.c_str()));
      fprintf(stderr, "[maint] %s %s %s B=%d %s: %.2f ms per rebuild\n", name.c_str(),
              mps[0].c_str(), ops.c_str(), B, mode.c_str(), avg_ms);
      if (mode == "rebuild_idx" && a.has("verify") && nb > 0) {
        size_t nqc = 0;
        int cfd = 0;
        int bad = verify_index(g, x_proj, nqc, cfd);
        fprintf(stderr,
                "[verify] mode=%s mismatches=%d (queries checked %zu, canon_forest_diff=%d, "
                "bad_adjacency=%lld)\n",
                mode.c_str(), bad, nqc, cfd, x_proj.bad_adjacency);
      }
      continue;
    }

    SigIndex x;
    configure(x, &g, P, kcap);
    x.with_forest = mode != "hscci";
    x.comp_rebuild = mode == "comp";
    x.bounded_marking = mode != "inc_full";
    x.whole_tree_repair = mode == "tree";
    x.certificates = mode != "nocert";
    if (mode != "inc" && mode != "hscci" && mode != "comp" && mode != "inc_full" &&
        mode != "tree" && mode != "nocert") {
      fprintf(stderr, "unknown mode %s\n", mode.c_str());
      exit(1);
    }
    apply_set_opts(x, a);
    x.build();

    FILE* fbatches = nullptr;
    FILE* fsig = nullptr;
    const bool do_dump = !dump_prefix.empty() && !dumped_once;
    if (do_dump) {
      write_init_and_map(dump_prefix, all_anchors, aid, init_w, x.G);
      fbatches = fopen((dump_prefix + ".batches").c_str(), "w");
      if (!fbatches) {
        fprintf(stderr, "cannot open %s.batches\n", dump_prefix.c_str());
        exit(1);
      }
      if (!dump_sigma_path.empty()) {
        fsig = fopen(dump_sigma_path.c_str(), "w");
        if (!fsig) {
          fprintf(stderr, "cannot open %s\n", dump_sigma_path.c_str());
          exit(1);
        }
      }
      x.on_delta = [&](const vector<pair<int, int>>& ddel, const vector<pair<int, int>>& dins) {
        fprintf(fbatches, "%d %zu %zu\n", B, dins.size(), ddel.size());
        for (auto [u, v] : ddel) {
          int au = aid[u], av = aid[v];
          if (au > av) std::swap(au, av);
          fprintf(fbatches, "%d %d\n", au, av);
        }
        for (auto [u, v] : dins) {
          int au = aid[u], av = aid[v];
          if (au > av) std::swap(au, av);
          fprintf(fbatches, "%d %d\n", au, av);
        }
      };
      dumped_once = true;
    }

    x.ms.clear();
    x.reset_inst();
    if (nb == 0) {
      if (fbatches) fclose(fbatches);
      if (fsig) fclose(fsig);
      continue;
    }

    double tot = 0;
    size_t pred_worth = 0;
    for (int b = 0; b < nb; ++b) {
      ChangeSet cs = ug.batch(ops, B);
      changes +=
          cs.edges.size() + cs.wchg.size() + cs.new_vertices.size() + cs.del_vertices.size();
      const size_t nupd = std::max<size_t>(
          1, cs.edges.size() + cs.wchg.size() + cs.new_vertices.size() + cs.del_vertices.size());

      bool may_pred = check_pred && x.adaptive_batch && x.inc_rate >= 0 && nupd >= x.large_min;
      std::unique_ptr<SigIndex> x_bak;
      if (may_pred) {
        x_bak.reset(new SigIndex(x));
        x_bak->on_delta = nullptr;
      }
      size_t pb_before = x.predicted_batches;

      Timer t;
      x.update(cs);
      double b_ms = t.ms() - 1000.0 * x.last_io_sec;
      if (b_ms < 0) b_ms = 0;
      tot += b_ms;
      btimes.push_back(b_ms);

      if (may_pred && x.predicted_batches > pb_before) {
        x_bak->adaptive_batch = false;
        Timer t_cf;
        x_bak->update(cs);
        double cf_ms = t_cf.ms();
        if (b_ms <= cf_ms) ++pred_worth;
      }

      if (fsig) {
        int maxk = 0;
        for (int u : all_anchors)
          if (u < g.n && g.alive[u] && u < (int)x.core.size()) maxk = std::max(maxk, x.core[u]);
        fprintf(fsig, "%d %zu %d\n", b, all_anchors.size(), maxk);
        for (size_t i = 0; i < all_anchors.size(); ++i) {
          int u = all_anchors[i];
          int cu = (u < g.n && g.alive[u] && u < (int)x.core.size()) ? x.core[u] : 0;
          int lim = (cu > 0 && u < (int)x.sig.size()) ? std::min(cu, (int)x.sig[u].size()) : 0;
          fprintf(fsig, "%d", lim);
          for (int k = 1; k <= lim; ++k) fprintf(fsig, " %.17g", x.s(u, k));
          fprintf(fsig, "\n");
        }
      }
    }
    if (fbatches) fclose(fbatches);
    if (fsig) fclose(fsig);

    std::sort(btimes.begin(), btimes.end());
    double p50 = pct_sorted(btimes, 0.50), p95 = pct_sorted(btimes, 0.95);
    double mx = btimes.empty() ? 0.0 : btimes.back();
    double down_avg = x.down_verts > 0 ? (double)x.down_events / (double)x.down_verts : 0.0;
    double up_avg = x.up_calls > 0 ? (double)x.up_band_sum / (double)x.up_calls : 0.0;
    double lvt_avg = (double)x.levels_touched_sum / (double)nb;
    double lvc_avg = (double)x.levels_changed_sum / (double)nb;
    string pw_str = check_pred ? fmt("%zu", pred_worth) : "";

    const MaintStats& m = x.ms;
    out.row(fmt("%s,%s,%s,%d,%d,%s,%llu,%.3f,%.3f,%.3f,%.3f,%.1f,%.3f,%.3f,%.3f,%.3f,%.1f,%.1f,"
                "%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%zu,%zu,%zu,%zu,%.3f,%.1f,%zu,%.2f,%zu,%.2f,%zu,%zu,%s%s",
                name.c_str(), mps[0].c_str(), ops.c_str(), B, nb, mode.c_str(),
                (unsigned long long)seed, tot / nb, p50, p95, mx, rusage_peak_mb(),
                1000 * m.t_delta / nb, 1000 * m.t_core / nb, 1000 * m.t_sigma / nb,
                1000 * m.t_forest / nb, (double)m.affected_anchors / nb, (double)m.dE_ins / nb,
                (double)m.dE_del / nb, (double)m.region / nb, (double)m.loose / nb,
                (double)m.dirty_nodes / nb, (double)m.sigma_changes / nb, changes / nb,
                x.levels_repaired, x.levels_rebuilt, x.levels_fallback, x.down_max, down_avg,
                up_avg, x.up_band_max, lvt_avg, x.levels_touched_max, lvc_avg, x.levels_changed_max,
                x.predicted_batches,
                pw_str.c_str(), sens_tail.c_str()));
    fprintf(stderr,
            "[maint] %s %s %s B=%d %s: %.3f ms/batch (p50 %.3f p95 %.3f max %.3f; core recomputes "
            "%zu, sigma level recomputes %zu; repair: cert %.1f ms, merges %zu, moves %zu, cert "
            "edges %zu, cert fail %zu, rebuild %.1f ms, uf %.1f ms; bulk forests %zu, switched "
            "batches %zu, predicted %zu%s)\n",
            name.c_str(), mps[0].c_str(), ops.c_str(), B, mode.c_str(), tot / nb, p50, p95, mx,
            x.core_recomputes, x.sigma_recomputes, 1000 * x.t_cert / nb, x.cert_merges,
            x.cert_moves, x.cert_edges, x.cert_fail, 1000 * x.t_rebuild / nb, 1000 * x.t_uf / nb,
            x.bulk_rebuilds, x.switched_batches, x.predicted_batches,
            check_pred ? fmt(" worth=%zu", pred_worth).c_str() : "");
    if (a.has("verify")) {
      size_t nqc = 0;
      int cfd = 0;
      int bad = verify_index(g, x, nqc, cfd);
      fprintf(stderr,
              "[verify] mode=%s mismatches=%d (queries checked %zu, canon_forest_diff=%d, "
              "bad_adjacency=%lld)\n",
              mode.c_str(), bad, nqc, cfd, x.bad_adjacency);
    }
  }
}

// ------------------------------------------------------------ correlation (P1-6)
static vector<double> midranks(const vector<double>& v) {
  size_t n = v.size();
  vector<size_t> idx(n);
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return v[a] < v[b]; });
  vector<double> r(n, 0.0);
  size_t i = 0;
  while (i < n) {
    size_t j = i + 1;
    while (j < n && v[idx[j]] == v[idx[i]]) ++j;
    double mr = 0.5 * (double)(i + j - 1) + 1.0;
    for (size_t t = i; t < j; ++t) r[idx[t]] = mr;
    i = j;
  }
  return r;
}

static double spearman(const vector<double>& x, const vector<double>& y) {
  if (x.size() != y.size() || x.size() < 2) return 0.0;
  vector<double> rx = midranks(x), ry = midranks(y);
  size_t n = x.size();
  double mx = 0, my = 0;
  for (size_t i = 0; i < n; ++i) {
    mx += rx[i];
    my += ry[i];
  }
  mx /= (double)n;
  my /= (double)n;
  double num = 0, dx2 = 0, dy2 = 0;
  for (size_t i = 0; i < n; ++i) {
    double dx = rx[i] - mx, dy = ry[i] - my;
    num += dx * dy;
    dx2 += dx * dx;
    dy2 += dy * dy;
  }
  if (!(dx2 > 0 && dy2 > 0)) return 0.0;
  return num / std::sqrt(dx2 * dy2);
}

static void run_corr(const HIN& g, const string& name, const Args& a) {
  Csv out(a.get("out"),
          "dataset,metapath,ops,batch,nb,mode,seed,anchors,E_P,max_core,spearman_w_core,"
          "spearman_w_hindeg,spearman_w_pdeg");
  int seed = a.geti("seed", 1);
  for (auto& mp : a.list("mp", "")) {
    MetaPath P = parse_metapath(g, mp);
    SigIndex x;
    configure(x, &g, P, 0);
    x.with_forest = false;
    Timer t;
    x.build();
    vector<int> anchors = g.vertices_of_type(P.anchor());
    vector<double> vw, vc, vhd, vpd;
    vw.reserve(anchors.size());
    vc.reserve(anchors.size());
    vhd.reserve(anchors.size());
    vpd.reserve(anchors.size());
    int maxc = 0;
    for (int u : anchors) {
      vw.push_back(g.w[u]);
      vc.push_back((double)x.core[u]);
      vhd.push_back((double)g.adj[u].size());
      vpd.push_back((double)x.G.adj[u].size());
      maxc = std::max(maxc, x.core[u]);
    }
    double r_core = spearman(vw, vc);
    double r_hdeg = spearman(vw, vhd);
    double r_pdeg = spearman(vw, vpd);
    out.row(fmt("%s,%s,corr,0,0,spearman,%d,%zu,%zu,%d,%.5f,%.5f,%.5f", name.c_str(), mp.c_str(),
                seed, anchors.size(), x.G.m, maxc, r_core, r_hdeg, r_pdeg));
    fprintf(stderr, "[corr] %s %s: rho(w,core)=%.4f rho(w,hindeg)=%.4f rho(w,pdeg)=%.4f (%.2fs)\n",
            name.c_str(), mp.c_str(), r_core, r_hdeg, r_pdeg, t.sec());
  }
}

// ------------------------------------------------------------ timestamp replay (P2)
static void run_replay(const HIN& g0, const string& name, const Args& a) {
  Csv out(a.get("out"), maint_header(false));
  vector<string> mps = a.list("mp", "");
  if (mps.size() != 1 || !a.has("stream")) {
    fprintf(stderr, "replay needs --mp M and --stream <edges_file>\n");
    exit(1);
  }
  const int B = a.geti("batch", 100);
  const int max_nb = a.geti("max_nb", INT_MAX);
  const int kcap = a.geti("kcap", 64);
  const int seed = a.geti("seed", 7);
  const string dump_prefix = a.get("dump_delta", "");

  vector<pair<int, int>> stream_edges;
  {
    FastReader r(a.get("stream"));
    if (!r.ok()) {
      fprintf(stderr, "cannot open --stream %s\n", a.get("stream").c_str());
      exit(1);
    }
    long long u, v;
    while (r.next_ll(u) && r.next_ll(v)) stream_edges.push_back({(int)u, (int)v});
  }
  const int total_nb =
      std::min(max_nb, (int)((stream_edges.size() + (size_t)B - 1) / (size_t)B));
  const int every = std::max(1, a.geti("rebuild_every", std::max(1, total_nb / 3)));

  MetaPath P0 = parse_metapath(g0, mps[0]);
  vector<int> all_anchors = g0.vertices_of_type(P0.anchor());
  vector<int> aid(g0.n, -1);
  vector<double> init_w(all_anchors.size(), 0.0);
  for (size_t i = 0; i < all_anchors.size(); ++i) {
    aid[all_anchors[i]] = (int)i;
    init_w[i] = g0.w[all_anchors[i]];
  }

  bool dumped_once = false;
  for (auto& mode : a.list("modes", "inc,hscci,rebuild")) {
    HIN g = g0;
    MetaPath P = parse_metapath(g, mps[0]);
    double changes = 0;
    vector<double> btimes;

    if (mode == "rebuild" || mode == "rebuild_c") {
      double tot = 0;
      int nreb = 0;
      for (int b = 0; b < total_nb; ++b) {
        size_t s0 = (size_t)b * (size_t)B;
        size_t s1 = std::min(stream_edges.size(), s0 + (size_t)B);
        for (size_t i = s0; i < s1; ++i) {
          if (g.add_edge(stream_edges[i].first, stream_edges[i].second)) changes += 1;
        }
        if ((b + 1) % every == 0 || b == total_nb - 1) {
          Timer t;
          SigIndex x;
          configure(x, &g, P, kcap);
          x.with_forest = mode == "rebuild";
          x.build();
          double ms_b = t.ms();
          tot += ms_b;
          btimes.push_back(ms_b);
          ++nreb;
        }
      }
      std::sort(btimes.begin(), btimes.end());
      double avg_ms = nreb > 0 ? tot / nreb : 0.0;
      out.row(fmt("%s,%s,replay,%d,%d,%s,%d,%.3f,%.3f,%.3f,%.3f,%.1f,,,,,,,,,,,,%.1f,,,,,,,,,,,",
                  name.c_str(), mps[0].c_str(), B, total_nb, mode.c_str(), seed, avg_ms,
                  pct_sorted(btimes, 0.50), pct_sorted(btimes, 0.95),
                  btimes.empty() ? 0.0 : btimes.back(), rusage_peak_mb(),
                  total_nb > 0 ? changes / total_nb : 0.0));
      fprintf(stderr, "[replay] %s %s B=%d nb=%d %s: %.2f ms per rebuild\n", name.c_str(),
              mps[0].c_str(), B, total_nb, mode.c_str(), avg_ms);
      continue;
    }

    SigIndex x;
    configure(x, &g, P, kcap);
    x.with_forest = mode != "hscci";
    x.build();

    FILE* fbatches = nullptr;
    if (!dump_prefix.empty() && !dumped_once) {
      write_init_and_map(dump_prefix, all_anchors, aid, init_w, x.G);
      fbatches = fopen((dump_prefix + ".batches").c_str(), "w");
      if (!fbatches) {
        fprintf(stderr, "cannot open %s.batches\n", dump_prefix.c_str());
        exit(1);
      }
      x.on_delta = [&](const vector<pair<int, int>>& ddel, const vector<pair<int, int>>& dins) {
        fprintf(fbatches, "%d %zu %zu\n", B, dins.size(), ddel.size());
        for (auto [u, v] : ddel) {
          int au = aid[u], av = aid[v];
          if (au > av) std::swap(au, av);
          fprintf(fbatches, "%d %d\n", au, av);
        }
        for (auto [u, v] : dins) {
          int au = aid[u], av = aid[v];
          if (au > av) std::swap(au, av);
          fprintf(fbatches, "%d %d\n", au, av);
        }
      };
      dumped_once = true;
    }

    x.ms.clear();
    x.reset_inst();
    double tot = 0;
    for (int b = 0; b < total_nb; ++b) {
      ChangeSet cs;
      size_t s0 = (size_t)b * (size_t)B;
      size_t s1 = std::min(stream_edges.size(), s0 + (size_t)B);
      for (size_t i = s0; i < s1; ++i) {
        auto [u, v] = stream_edges[i];
        if (g.add_edge(u, v)) cs.edges.push_back({u, v});
      }
      changes += cs.edges.size();
      Timer t;
      x.update(cs);
      double b_ms = t.ms() - 1000.0 * x.last_io_sec;
      if (b_ms < 0) b_ms = 0;
      tot += b_ms;
      btimes.push_back(b_ms);
    }
    if (fbatches) fclose(fbatches);

    std::sort(btimes.begin(), btimes.end());
    double down_avg = x.down_verts > 0 ? (double)x.down_events / (double)x.down_verts : 0.0;
    double up_avg = x.up_calls > 0 ? (double)x.up_band_sum / (double)x.up_calls : 0.0;
    double lvt_avg = total_nb > 0 ? (double)x.levels_touched_sum / (double)total_nb : 0.0;
    double lvc_avg = total_nb > 0 ? (double)x.levels_changed_sum / (double)total_nb : 0.0;
    const MaintStats& m = x.ms;
    out.row(fmt("%s,%s,replay,%d,%d,%s,%d,%.3f,%.3f,%.3f,%.3f,%.1f,%.3f,%.3f,%.3f,%.3f,%.1f,%.1f,"
                "%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%zu,%zu,%zu,%zu,%.3f,%.1f,%zu,%.2f,%zu,%.2f,%zu,%zu,",
                name.c_str(), mps[0].c_str(), B, total_nb, mode.c_str(), seed,
                total_nb > 0 ? tot / total_nb : 0.0, pct_sorted(btimes, 0.50),
                pct_sorted(btimes, 0.95), btimes.empty() ? 0.0 : btimes.back(), rusage_peak_mb(),
                1000 * m.t_delta / std::max(1, total_nb), 1000 * m.t_core / std::max(1, total_nb),
                1000 * m.t_sigma / std::max(1, total_nb),
                1000 * m.t_forest / std::max(1, total_nb),
                (double)m.affected_anchors / std::max(1, total_nb),
                (double)m.dE_ins / std::max(1, total_nb),
                (double)m.dE_del / std::max(1, total_nb),
                (double)m.region / std::max(1, total_nb), (double)m.loose / std::max(1, total_nb),
                (double)m.dirty_nodes / std::max(1, total_nb),
                (double)m.sigma_changes / std::max(1, total_nb),
                changes / std::max(1, total_nb), x.levels_repaired, x.levels_rebuilt,
                x.levels_fallback, x.down_max, down_avg, up_avg, x.up_band_max, lvt_avg,
                x.levels_touched_max, lvc_avg, x.levels_changed_max, x.predicted_batches));
    fprintf(stderr, "[replay] %s %s B=%d nb=%d %s: %.3f ms/batch\n", name.c_str(), mps[0].c_str(),
            B, total_nb, mode.c_str(), total_nb > 0 ? tot / total_nb : 0.0);
    if (a.has("verify")) {
      size_t nqc = 0;
      int cfd = 0;
      int bad = verify_index(g, x, nqc, cfd);
      fprintf(stderr,
              "[verify] replay mode=%s mismatches=%d (queries checked %zu, canon_forest_diff=%d)\n",
              mode.c_str(), bad, nqc, cfd);
    }
  }
}

// --------------------------------------------------------------- stability
static void run_stability(const HIN& g0, const vector<double>& base_w0, const string& name,
                          const Args& a) {
  Csv out(a.get("out"),
          "dataset,metapath,k,ops,batch,step,model,nq,avg_size,jac_prev,jac_init,frac_changed,"
          "frac_lost,nb,mode,seed");
  vector<string> mps = a.list("mp", "");
  if (mps.size() != 1) {
    fprintf(stderr, "stability needs exactly one --mp\n");
    exit(1);
  }
  const string ops = a.get("ops", "mix");
  const int B = a.geti("batch", 10), nb = a.geti("nb", 10), nq = a.geti("nq", 100);
  const int kcap = a.geti("kcap", 64), seed = a.geti("seed", 1);
  const bool tiebreak = a.has("tiebreak");
  vector<int> ks;
  for (auto& s : a.list("ks", "8")) ks.push_back(atoi(s.c_str()));
  for (int k : ks) {
    HIN g = g0;
    MetaPath P = parse_metapath(g, mps[0]);
    RNG.seed(seed * 7919 + k);
    SigIndex x;
    configure(x, &g, P, kcap);
    x.build();
    vector<int> qs = sample_queries(g, x, k, 4 * nq);
    std::sort(qs.begin(), qs.end());
    qs.erase(std::unique(qs.begin(), qs.end()), qs.end());
    std::shuffle(qs.begin(), qs.end(), RNG);
    if ((int)qs.size() > nq) qs.resize(nq);
    const int Q = (int)qs.size();
    if (!Q) continue;
    auto csh = [&](int q, vector<int>& C) {
      C.clear();
      if (!g.alive[q] || x.core[q] < k) return;
      Marker& mk = x.mkR;
      mk.next();
      mk.set(q);
      C.push_back(q);
      for (size_t i = 0; i < C.size(); ++i)
        for (int y : x.G.adj[C[i]])
          if (x.core[y] >= k && !mk.test_set(y)) C.push_back(y);
      std::sort(C.begin(), C.end());
    };
    auto hsc = [&](int q, vector<int>& C) {
      C.clear();
      if (!g.alive[q]) return;
      x.query(q, k, C);
      std::sort(C.begin(), C.end());
    };
    vector<vector<int>> h0(Q), hp(Q), c0(Q), cp(Q);
    for (int i = 0; i < Q; ++i) {
      hsc(qs[i], h0[i]);
      csh(qs[i], c0[i]);
    }
    hp = h0;
    cp = c0;
    UpdateGen ug(g, {P}, tiebreak, &base_w0);
    vector<int> cur;
    for (int step = 1; step <= nb; ++step) {
      ChangeSet cs = ug.batch(ops, B);
      x.update(cs);
      for (int model = 0; model < 2; ++model) {
        double sz = 0, jp = 0, ji = 0, ch = 0, lost = 0;
        for (int i = 0; i < Q; ++i) {
          if (model == 0) hsc(qs[i], cur);
          else csh(qs[i], cur);
          auto& prev = model == 0 ? hp[i] : cp[i];
          auto& init = model == 0 ? h0[i] : c0[i];
          sz += cur.size();
          jp += jaccard(cur, prev);
          ji += jaccard(cur, init);
          ch += cur != prev;
          lost += cur.empty();
          prev.swap(cur);
        }
        const char* mstr = model == 0 ? "HSC" : "CSH";
        out.row(fmt("%s,%s,%d,%s,%d,%d,%s,%d,%.2f,%.4f,%.4f,%.4f,%.4f,%d,%s,%d", name.c_str(),
                    mps[0].c_str(), k, ops.c_str(), B, step, mstr, Q, sz / Q, jp / Q, ji / Q,
                    ch / Q, lost / Q, nb, mstr, seed));
      }
    }
  }
}

// ---------------------------------------------------------------- community
static void run_community(const HIN& g, const string& name, const Args& a) {
  (void)name;
  vector<string> mps = a.list("mp", "");
  int q = a.geti("q", -1);
  if (mps.size() != 1 || q < 0 || q >= g.n) {
    fprintf(stderr, "community needs one --mp and --q <vertex id>\n");
    exit(1);
  }
  MetaPath P = parse_metapath(g, mps[0]);
  SigIndex x;
  configure(x, &g, P, a.geti("kcap", 64));
  x.build();
  printf("# q=%d w=%g core=%d\n", q, x.w[q], x.core[q]);
  for (int y : x.G.adj[q]) printf("0 NBR %d %g %d\n", y, x.w[y], x.core[y]);
  vector<int> C;
  Marker mk_th;
  mk_th.ensure(g.n);
  for (auto& ks : a.list("ks", "4,8")) {
    int k = atoi(ks.c_str());
    x.query(q, k, C);
    for (int v : C) printf("%d HSC %d %g %g\n", k, v, x.w[v], x.s(v, k));
    query_th(x, q, k, mk_th, C);
    for (int v : C) printf("%d TH %d %g %g\n", k, v, x.w[v], x.s(v, k));
    if (x.core[q] < k) continue;
    vector<int> D{q};
    x.mkR.next();
    x.mkR.set(q);
    for (size_t i = 0; i < D.size(); ++i)
      for (int y : x.G.adj[D[i]])
        if (x.core[y] >= k && !x.mkR.test_set(y)) D.push_back(y);
    for (int v : D) printf("%d CSH %d %g %g\n", k, v, x.w[v], x.s(v, k));
  }
}

// -------------------------------------------------------------------- main
int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr,
            "usage: %s <dataset_dir> stats|census|build|query|effect|maint|corr|replay|stability|"
            "community --mp M[,M...] [options]\n",
            argv[0]);
    return 1;
  }
  string dir = argv[1], cmd = argv[2];
  Args a(argc, argv, 3);
  RNG.seed(a.geti("seed", 1));
  string name = a.get("name", base_name(dir));
  Timer t;
  HIN g;
  g.load(dir);
  if (a.has("sample")) g = subsample(g, a.getd("sample", 1.0));
  string wmode = a.get("weights", "real");
  if (wmode != "real") {
    vector<int> types;
    for (auto& mp : a.list("mp", "")) {
      int t0 = parse_metapath(g, mp).anchor();
      if (std::find(types.begin(), types.end(), t0) == types.end()) types.push_back(t0);
    }
    synth_weights(g, wmode, types);
    name += "[" + wmode + "]";
  }
  vector<double> base_w = g.w;
  if (a.has("tiebreak")) {
    for (int v = 0; v < g.n; ++v) g.w[v] = base_w[v] + 1e-9 * (double)v;
  }
  fprintf(stderr, "[load] %s: n=%d m=%zu (%.1fs)\n", name.c_str(), g.n, g.m, t.sec());
  if (cmd == "stats") run_stats(g, name, a);
  else if (cmd == "census") run_census(g, name, a);
  else if (cmd == "build") run_build(g, name, a);
  else if (cmd == "query") run_query(g, name, a);
  else if (cmd == "effect") run_effect(g, name, a);
  else if (cmd == "maint") run_maint(g, base_w, name, a);
  else if (cmd == "corr") run_corr(g, name, a);
  else if (cmd == "replay") run_replay(g, name, a);
  else if (cmd == "stability") run_stability(g, base_w, name, a);
  else if (cmd == "community") run_community(g, name, a);
  else {
    fprintf(stderr, "unknown command %s\n", cmd.c_str());
    return 1;
  }
  return 0;
}
