// Randomized tests.
//  * static: projection, sigma_k, HSCI (union-find and recursive peeling),
//    HSCCI (factorized and materialized), HSCQ, HSCAQ and Basic against brute
//    force on small random HINs;
//  * dynamic: indexes maintained under random update batches (edge and vertex
//    insertions/deletions, significance changes) against indexes rebuilt from
//    scratch, for every maintenance configuration.
#include <memory>

#include "../src/brute.h"
#include "../src/index.h"
#include "../src/online.h"

using namespace sach;

static std::mt19937_64 rng(12345);
static int rnd(int a, int b) { return a + (int)(rng() % (uint64_t)(b - a + 1)); }

static int fails = 0;
static long long n_checked = 0, n_queries = 0;

struct Gen {
  int nA, nB, nC, mAB, mBC, mAA, W;
};

static HIN random_hin(const Gen& G) {
  HIN g;
  int A = g.add_type("A"), B = g.add_type("B"), C = g.add_type("C");
  for (int i = 0; i < G.nA; ++i) g.add_vertex(A, rnd(1, G.W));
  for (int i = 0; i < G.nB; ++i) g.add_vertex(B, 0);
  for (int i = 0; i < G.nC; ++i) g.add_vertex(C, 0);
  auto va = [&]() { return rnd(0, G.nA - 1); };
  auto vb = [&]() { return G.nA + rnd(0, G.nB - 1); };
  auto vc = [&]() { return G.nA + G.nB + rnd(0, G.nC - 1); };
  for (int i = 0; i < G.mAB; ++i) g.push_raw(va(), vb());
  for (int i = 0; i < G.mBC; ++i) g.push_raw(vb(), vc());
  for (int i = 0; i < G.mAA; ++i) g.push_raw(va(), va());
  g.finalize();
  return g;
}

static void fail(const string& what) {
  ++fails;
  if (fails <= 30) fprintf(stderr, "FAIL: %s\n", what.c_str());
}

static vector<int> sorted(vector<int> v) {
  std::sort(v.begin(), v.end());
  return v;
}

static void check_static(const HIN& g, const string& mp, bool full) {
  MetaPath P = parse_metapath(g, mp);
  SigIndex idx;
  idx.g = &g;
  idx.P = P;
  idx.build();
  vector<int> anchors = g.vertices_of_type(P.anchor());
  for (int u : anchors)
    if (brute_pnbrs(g, P, u) != idx.G.adj[u]) fail(mp + ": projection");
  int K = 0;
  for (int u : anchors) K = std::max(K, idx.core[u]);
  for (int k = 1; k <= K; ++k) {
    vector<double> bs = brute_sigma(idx.G, anchors, g.w, k);
    for (int u : anchors)
      if (bs[u] != idx.s(u, k)) fail(mp + ": sigma");
  }
  // conference-style construction gives the same forest
  SigIndex pe;
  pe.g = &g;
  pe.P = P;
  pe.with_forest = false;
  pe.build();
  pe.build_forests_peel();
  if (pe.F.size() != idx.F.size()) {
    fail(mp + ": peel levels");
  } else {
    for (size_t k = 0; k < pe.F.size(); ++k)
      if (pe.F[k].nalive != idx.F[k].nalive) fail(mp + ": peel node count");
    if (compare_canonical_forests(pe, idx) != 0) fail(mp + ": peel canonical forest");
  }
  LocalSearch ls, la;
  ls.init(&g, P, false);
  la.init(&g, P, true);
  vector<int> a;
  for (int k = 1; k <= K + 1; ++k)
    for (int q : anchors) {
      vector<int> ref = brute_hsc(idx.G, anchors, g.w, q, k);
      ++n_checked;
      idx.query(q, k, a);
      if (sorted(a) != ref) fail(mp + ": HSCI query");
      if (pe.F.size() == idx.F.size()) {
        pe.query(q, k, a);
        if (sorted(a) != ref) fail(mp + ": peel query");
      }
      idx.query_compact(q, k, a, true);
      if (sorted(a) != ref) fail(mp + ": HSCCI-F query");
      idx.query_compact(q, k, a, false);
      if (sorted(a) != ref) fail(mp + ": HSCCI-M query");
      ls.hscq(q, k, a);
      if (sorted(a) != ref) fail(mp + ": HSCQ");
      la.hscaq(q, k, a);
      if (sorted(a) != ref) fail(mp + ": HSCAQ");
      if (full) {
        hsc_basic(g, P, q, k, a);
        if (sorted(a) != ref) fail(mp + ": Basic");
      }
    }
}

// Random update batch, applied to g; returns the change set.
static ChangeSet random_batch(HIN& g, int ops, int W) {
  ChangeSet cs;
  const int A = g.get_type("A"), B = g.get_type("B"), C = g.get_type("C");
  auto rand_alive = [&](int t) -> int {
    for (int tries = 0; tries < 200; ++tries) {
      int v = rnd(0, g.n - 1);
      if (g.alive[v] && (t < 0 || g.type[v] == t)) return v;
    }
    return -1;
  };
  for (int o = 0; o < ops; ++o) {
    int kind = rnd(0, 9);
    if (kind <= 2) {  // edge insertion A-B, B-C or A-A
      int t1 = kind == 1 ? B : A;
      int t2 = kind == 0 ? B : (kind == 1 ? C : A);
      int u = rand_alive(t1), v = rand_alive(t2);
      if (u >= 0 && v >= 0 && g.add_edge(u, v)) cs.edges.push_back({u, v});
    } else if (kind <= 5) {  // edge deletion
      int u = -1;
      for (int tries = 0; tries < 200 && u < 0; ++tries) {
        int x = rand_alive(-1);
        if (x >= 0 && !g.adj[x].empty()) u = x;
      }
      if (u < 0) continue;
      int v = g.adj[u][rnd(0, (int)g.adj[u].size() - 1)];
      g.remove_edge(u, v);
      cs.edges.push_back({u, v});
    } else if (kind <= 7) {  // significance change
      int v = rand_alive(A);
      if (v < 0) continue;
      double nw = rnd(1, W);
      cs.wchg.push_back({v, g.w[v], nw});
      g.w[v] = nw;
    } else if (kind == 8) {  // vertex insertion with 1-4 edges
      int t = rnd(0, 2);
      int v = g.add_vertex(t, t == A ? rnd(1, W) : 0);
      cs.new_vertices.push_back(v);
      int d = rnd(1, 4);
      for (int i = 0; i < d; ++i) {
        int tt = t == A ? (rnd(0, 1) ? B : A) : (t == B ? (rnd(0, 1) ? A : C) : B);
        int u = rand_alive(tt);
        if (u >= 0 && g.add_edge(v, u)) cs.edges.push_back({v, u});
      }
    } else {  // vertex deletion
      int v = rand_alive(-1);
      if (v < 0) continue;
      for (auto e : g.remove_vertex(v)) cs.edges.push_back(e);
      cs.del_vertices.push_back(v);
    }
  }
  return cs;
}

static string g_before;  // forest dump before the failing update (SACH_STOP)
static string dump_forest(SigIndex& x) {
  string out;
  char buf[256];
  for (int k = 1; k <= std::min(2, x.levels()); ++k) {
    snprintf(buf, sizeof buf, " k=%d:\n", k);
    out += buf;
    for (int i = 0; i < (int)x.F[k - 1].nodes.size(); ++i) {
      auto& X = x.F[k - 1].nodes[i];
      if (!X.alive) continue;
      snprintf(buf, sizeof buf, "  node %d lev=%g parent=%d own:", i, X.level, X.parent);
      out += buf;
      for (int v : X.own) out += " " + std::to_string(v);
      out += " kids:";
      for (int c : X.kids) out += " " + std::to_string(c);
      out += "\n";
    }
  }
  return out;
}
static void compare_index(const HIN& g, SigIndex& inc, const string& tag) {
  SigIndex ref;
  ref.g = &g;
  ref.P = inc.P;
  ref.Kcap = inc.Kcap;
  ref.with_forest = inc.with_forest;
  ref.build();
  vector<int> anchors = g.vertices_of_type(inc.P.anchor());
  const bool dbg = getenv("SACH_DEBUG") != nullptr;
  int bad = 0;
  for (int u : anchors) {
    if (inc.core[u] != ref.core[u]) {
      ++bad;
      if (dbg) fprintf(stderr, "[%s] core u=%d inc=%d ref=%d\n", tag.c_str(), u, inc.core[u], ref.core[u]);
    }
    if (inc.sig[u] != ref.sig[u]) {
      ++bad;
      if (dbg) {
        fprintf(stderr, "[%s] sig u=%d inc:", tag.c_str(), u);
        for (double x : inc.sig[u]) fprintf(stderr, " %g", x);
        fprintf(stderr, " ref:");
        for (double x : ref.sig[u]) fprintf(stderr, " %g", x);
        fprintf(stderr, "\n");
      }
    }
    if (inc.G.adj[u] != ref.G.adj[u]) ++bad;
    if (inc.pr.R[u] != ref.pr.R[u]) ++bad;
    // run-length profile (HSCCI query representation) agrees with the arrays
    for (int k = 1; k <= (int)ref.sig[u].size() + 1; ++k)
      if (inc.s_rl(u, k) != ref.s(u, k)) {
        ++bad;
        if (dbg) fprintf(stderr, "[%s] rl u=%d k=%d rl=%g ref=%g\n", tag.c_str(), u, k, inc.s_rl(u, k), ref.s(u, k));
        break;
      }
  }
  for (int v = 0; v < g.n; ++v)
    if (!g.alive[v] && (!inc.sig[v].empty() || !inc.G.adj[v].empty())) ++bad;
  if (inc.G.m != ref.G.m) ++bad;
  if (inc.bad_adjacency != 0) ++bad;
  int K = 0;
  if (inc.with_forest) {
    if (inc.levels() != ref.levels()) {
      ++bad;
      if (dbg) fprintf(stderr, "[%s] levels inc=%d ref=%d\n", tag.c_str(), inc.levels(), ref.levels());
    } else {
      for (int k = 0; k < ref.levels(); ++k)
        if (inc.F[k].nalive != ref.F[k].nalive) {
          ++bad;
          if (dbg)
            fprintf(stderr, "[%s] nodes k=%d inc=%d ref=%d\n", tag.c_str(), k + 1, inc.F[k].nalive,
                    ref.F[k].nalive);
        }
      int cf_bad = compare_canonical_forests(inc, ref);
      if (cf_bad) {
        bad += cf_bad;
        if (dbg) fprintf(stderr, "[%s] canonical forest diff levels=%d\n", tag.c_str(), cf_bad);
      }
    }
    K = ref.levels();
  } else {
    for (auto& sv : ref.sig) K = std::max(K, (int)sv.size());
  }
  // HSCI: all levels for up to 120 queries. HSCCI answers are a function of
  // sigma and the projected graph, which are compared exactly above, so a few
  // factorized-BFS queries on low levels suffice.
  const bool forest_q = inc.with_forest && inc.levels() == ref.levels();
  vector<int> qs = anchors;
  std::shuffle(qs.begin(), qs.end(), rng);
  if (qs.size() > (forest_q ? 120u : 20u)) qs.resize(forest_q ? 120 : 20);
  const int Kq = forest_q ? K + 1 : std::min(K + 1, 6);
  vector<int> a, b;
  for (int q : qs)
    for (int k = 1; k <= Kq; ++k) {
      if (forest_q) {
        inc.query(q, k, a);
        ref.query(q, k, b);
      } else {
        inc.query_compact(q, k, a, true);
        ref.query_compact(q, k, b, false);
      }
      ++n_queries;
      if (sorted(a) != sorted(b)) ++bad;
    }
  if (bad) {
    fail(tag + ": " + std::to_string(bad) + " mismatches");
    if (getenv("SACH_STOP")) {
      auto dump = [&](SigIndex& x, const char* nm) {
        for (int k = 1; k <= std::min(2, x.levels()); ++k) {
          fprintf(stderr, "%s k=%d:\n", nm, k);
          for (int i = 0; i < (int)x.F[k - 1].nodes.size(); ++i) {
            auto& X = x.F[k - 1].nodes[i];
            if (!X.alive) continue;
            fprintf(stderr, "  node %d lev=%g parent=%d own:", i, X.level, X.parent);
            for (int v : X.own) fprintf(stderr, " %d", v);
            fprintf(stderr, " kids:");
            for (int c : X.kids) fprintf(stderr, " %d", c);
            fprintf(stderr, "\n");
          }
        }
      };
      if (inc.with_forest) {
        fprintf(stderr, "BEFORE%s", g_before.c_str());
        dump(inc, "INC");
        dump(ref, "REF");
      }
      for (int u : anchors) {
        fprintf(stderr, "v%d w=%g sig:", u, g.w[u]);
        for (double x : ref.sig[u]) fprintf(stderr, " %g", x);
        fprintf(stderr, " adj:");
        for (int y : ref.G.adj[u]) fprintf(stderr, " %d", y);
        fprintf(stderr, "\n");
      }
      exit(2);
    }
  }
}

static bool g_hybrid = true, g_bounded = true, g_adaptive = true, g_force_sigma = false, g_cert = true;
static bool g_defer = true, g_partial = false;  // deferred level recomputation; partial fallbacks
static int g_W = 6;
static size_t g_large_min = 10;  // small, so that both batch regimes are tested
static size_t c_batches = 0, c_rep = 0, c_reb = 0, c_fb = 0, c_core = 0, c_sig = 0, c_sw = 0, c_bulk = 0;

static void setup(SigIndex& x, const HIN* g, const MetaPath& P, int Kcap, bool forest,
                  bool whole_tree, bool comp) {
  x.g = g;
  x.P = P;
  x.Kcap = Kcap;
  x.with_forest = forest;
  x.whole_tree_repair = whole_tree;
  x.comp_rebuild = comp;
  x.bounded_marking = g_bounded;
  x.hybrid_forest = g_hybrid;
  x.hybrid_sigma = g_hybrid;
  x.adaptive_core = g_adaptive;
  x.certificates = g_cert;
  x.defer_recompute = g_defer;
  x.large_min = g_large_min;
  if (g_force_sigma) {
    x.sigma_ratio = 0;
    x.down_budget = 0;
  }
  if (g_partial) {  // some levels fall back, others are maintained
    x.sigma_ratio = 0.15;
    x.down_budget = 0.03;
  }
  x.build();
}

static void check_dynamic(const HIN& gp, const vector<string>& mps, int batches, int ops,
                          bool whole_tree, int Kcap, bool comp = false) {
  HIN g = gp;
  vector<std::unique_ptr<SigIndex>> idx;
  for (auto& s : mps) {
    MetaPath P = parse_metapath(g, s);
    idx.emplace_back(new SigIndex);
    setup(*idx.back(), &g, P, Kcap, true, whole_tree, comp);
    idx.emplace_back(new SigIndex);
    setup(*idx.back(), &g, P, Kcap, false, false, comp);
  }
  char cfg[160];
  snprintf(cfg, sizeof cfg, "ops=%d tree=%d Kcap=%d comp=%d hyb=%d bnd=%d adp=%d fs=%d cert=%d defer=%d part=%d",
           ops, (int)whole_tree, Kcap == INT_MAX ? -1 : Kcap, (int)comp, (int)g_hybrid, (int)g_bounded,
           (int)g_adaptive, (int)g_force_sigma, (int)g_cert, (int)g_defer, (int)g_partial);
  const bool prog = getenv("SACH_PROGRESS") != nullptr;
  for (int b = 0; b < batches; ++b) {
    ChangeSet cs = random_batch(g, ops, g_W);
    for (auto& x : idx) {
      Timer tu;
      if (getenv("SACH_STOP") && x->with_forest) {
        g_before = dump_forest(*x);
        g_before += " cs: edges";
        for (auto [a, b] : cs.edges) g_before += " " + std::to_string(a) + "-" + std::to_string(b);
        g_before += " w";
        for (auto& [v, ow, nw] : cs.wchg) g_before += " " + std::to_string(v);
        g_before += " newv";
        for (int v : cs.new_vertices) g_before += " " + std::to_string(v);
        g_before += " delv";
        for (int v : cs.del_vertices) g_before += " " + std::to_string(v);
        g_before += "\n";
      }
      x->update(cs);
      if (prog)
        fprintf(stderr, "[prog] %s %s %s batch=%d update=%.3fs\n", x->P.name.c_str(),
                x->with_forest ? "HSCI" : "HSCCI", cfg, b, tu.sec());
      compare_index(g, *x, x->P.name + (x->with_forest ? " HSCI " : " HSCCI ") + cfg +
                               " batch=" + std::to_string(b));
    }
    ++c_batches;
  }
  for (auto& x : idx) {
    c_rep += x->levels_repaired;
    c_reb += x->levels_rebuilt;
    c_fb += x->levels_fallback;
    c_sw += x->switched_batches;
    c_bulk += x->bulk_rebuilds;
    c_core += x->core_recomputes;
    c_sig += x->sigma_recomputes;
  }
}

int main(int argc, char** argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 30;
  int big = argc > 2 ? atoi(argv[2]) : 2;
  const vector<string> mps = {"A-B-A", "A-B-C-B-A", "A-A-A", "A-B-A-B-A"};
  Timer t;
  for (int r = 0; r < rounds; ++r) {
    Gen G{rnd(6, 30), rnd(3, 15), rnd(2, 6), rnd(10, 60), rnd(5, 25), rnd(0, 30), rnd(2, 8)};
    HIN g = random_hin(G);
    for (auto& mp : mps) check_static(g, mp, r < 10);
  }
  printf("static: %d rounds, %lld (q,k) pairs checked, failures=%d (%.1fs)\n", rounds, n_checked,
         fails, t.sec());
  fflush(stdout);
  t.reset();
  for (int r = 0; r < rounds; ++r) {
    Gen G{rnd(8, 30), rnd(3, 12), rnd(2, 6), rnd(15, 60), rnd(5, 20), rnd(0, 30), rnd(2, 6)};
    HIN g = random_hin(G);
    g_W = G.W;
    check_dynamic(g, mps, 8, rnd(1, 12), false, INT_MAX);
    check_dynamic(g, mps, 4, rnd(1, 12), true, INT_MAX);
    check_dynamic(g, mps, 4, rnd(1, 12), false, 2);
    check_dynamic(g, mps, 4, rnd(1, 12), false, INT_MAX, true);
    g_hybrid = false;
    check_dynamic(g, mps, 6, rnd(1, 12), false, INT_MAX);
    check_dynamic(g, mps, 3, rnd(1, 12), false, 2);
    g_hybrid = true;
    g_bounded = false;
    check_dynamic(g, mps, 4, rnd(1, 12), false, INT_MAX);
    g_bounded = true;
    g_adaptive = false;
    check_dynamic(g, mps, 4, rnd(1, 12), false, INT_MAX);
    g_adaptive = true;
    g_force_sigma = true;
    check_dynamic(g, mps, 4, rnd(1, 12), false, INT_MAX);
    check_dynamic(g, mps, 3, rnd(1, 12), false, 2);
    g_force_sigma = false;
    g_cert = false;
    check_dynamic(g, mps, 4, rnd(1, 12), false, INT_MAX);
    g_hybrid = false;
    check_dynamic(g, mps, 4, rnd(1, 12), false, INT_MAX);
    g_hybrid = true;
    g_cert = true;
    g_partial = true;
    check_dynamic(g, mps, 6, rnd(1, 12), false, INT_MAX);
    check_dynamic(g, mps, 3, rnd(1, 12), false, 3);
    g_defer = false;
    check_dynamic(g, mps, 4, rnd(1, 12), false, INT_MAX);
    g_defer = true;
    g_partial = false;
  }
  printf("dynamic: %zu batches, %lld queries compared, failures=%d (%.1fs)\n", c_batches, n_queries,
         fails, t.sec());
  fflush(stdout);
  t.reset();
  for (int r = 0; r < big; ++r) {
    Gen G{rnd(150, 400), rnd(60, 150), rnd(10, 40), rnd(500, 1500), rnd(100, 300), rnd(100, 600),
          r % 2 ? 6 : 60};
    HIN g = random_hin(G);
    g_W = G.W;
    check_dynamic(g, {"A-B-A", "A-A-A", "A-B-C-B-A"}, 15, rnd(1, 40), false, INT_MAX);
    check_dynamic(g, {"A-B-A"}, 5, rnd(1, 40), false, 3);
    check_dynamic(g, {"A-B-A"}, 5, rnd(1, 40), false, INT_MAX, true);
    g_hybrid = false;
    check_dynamic(g, {"A-B-A", "A-B-C-B-A"}, 8, rnd(1, 40), false, INT_MAX);
    g_cert = false;
    check_dynamic(g, {"A-B-A"}, 5, rnd(1, 40), false, INT_MAX);
    g_cert = true;
    g_hybrid = true;
    g_force_sigma = true;
    check_dynamic(g, {"A-B-A"}, 5, rnd(1, 40), false, INT_MAX);
    g_force_sigma = false;
    g_partial = true;
    check_dynamic(g, {"A-B-A", "A-B-C-B-A"}, 6, rnd(1, 40), false, INT_MAX);
    g_partial = false;
    g_adaptive = false;
    check_dynamic(g, {"A-B-A", "A-A-A"}, 5, rnd(1, 40), false, INT_MAX);
    g_adaptive = true;
  }
  printf("big: %d rounds, failures=%d (%.1fs)\n", big, fails, t.sec());
  printf("levels repaired=%zu rebuilt=%zu fallback=%zu; core recomputes=%zu; sigma level "
         "recomputes=%zu; switched batches=%zu; bulk forest rebuilds=%zu\n",
         c_rep, c_reb, c_fb, c_core, c_sig, c_sw, c_bulk);
  if (fails) {
    printf("FAILURES: %d\n", fails);
    return 1;
  }
  printf("ALL TESTS PASSED\n");
  return 0;
}
