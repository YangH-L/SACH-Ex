// HSCI (merge forests of sigma_k), HSCCI (sigma profiles + factorized
// projection) and their incremental maintenance under HIN updates.
#pragma once
#include "sigma.h"

namespace sach {

struct FNode {
  double level = 0;
  int parent = -1;
  vector<int> own, kids;
  bool alive = true;
  uint32_t dmark = 0;   // dirty stamp during repair
  uint32_t bst = 0;     // block-lookup memo stamp
  int broot = -1;       // memoized block root
  uint32_t gst = 0;     // gap-walk memo stamp (no dirty ancestor)
  int rid = 0;          // region id during repair (0 = root group)
};

struct Forest {
  vector<FNode> nodes;
  vector<int> freel;
  int nalive = 0;
  int alloc(double lv) {
    int id;
    if (!freel.empty()) {
      id = freel.back();
      freel.pop_back();
      nodes[id] = FNode();
    } else {
      id = (int)nodes.size();
      nodes.emplace_back();
    }
    nodes[id].level = lv;
    nodes[id].alive = true;
    ++nalive;
    return id;
  }
  void release(int id) {
    FNode& x = nodes[id];
    x.alive = false;
    vector<int>().swap(x.own);
    vector<int>().swap(x.kids);
    x.parent = -1;
    freel.push_back(id);
    --nalive;
  }
  void clear() {
    nodes.clear();
    freel.clear();
    nalive = 0;
  }
};

struct LevelDirty {
  std::unordered_map<int, double> old;   // first pre-batch sigma value
  vector<pair<int, int>> edges;          // projected edges changed in batch
  void clear() {
    old.clear();
    edges.clear();
  }
  bool empty() const { return old.empty() && edges.empty(); }
};

struct ChangeSet {
  vector<pair<int, int>> edges;                       // HIN edges inserted or deleted
  vector<std::tuple<int, double, double>> wchg;      // (v, old w, new w)
  vector<int> new_vertices, del_vertices;
};

struct BuildStats {
  double t_proj = 0, t_mat = 0, t_core = 0, t_sigma = 0, t_forest = 0;
  double total() const { return t_proj + t_mat + t_core + t_sigma + t_forest; }
};

struct MaintStats {
  double t_delta = 0, t_core = 0, t_sigma = 0, t_forest = 0;
  size_t affected_anchors = 0, dE_ins = 0, dE_del = 0, region = 0, loose = 0,
         dirty_nodes = 0, sigma_changes = 0, batches = 0;
  double total() const { return t_delta + t_core + t_sigma + t_forest; }
  void clear() { *this = MaintStats(); }
};

inline bool dbg1() { static const bool on = getenv("SACH_DEBUG") != nullptr; return on; }
inline bool dbg2() { static const bool on = getenv("SACH_DEBUG2") != nullptr; return on; }
inline bool dbg3() { static const bool on = getenv("SACH_DEBUG3") != nullptr; return on; }

struct SigIndex {
  // ---------------------------------------------------------- configuration
  const HIN* g = nullptr;
  MetaPath P;
  int Kcap = INT_MAX;
  bool with_forest = true;         // false: HSCCI (profiles only)
  bool whole_tree_repair = false;  // ablation: rebuild whole affected trees
  bool comp_rebuild = false;       // baseline: recompute sigma per affected
                                   // k-core component (implies whole trees)
  bool bounded_marking = true;     // level-bounded dirty marking + check
  bool hybrid_forest = true;       // rebuild a level if too much is loose
  double rebuild_ratio = 0.3;      //   ... more than this fraction
  bool adaptive_core = true;       // switch to full core decomposition when
                                   // incremental core maintenance gets slower
  bool hybrid_sigma = true;        // recompute a level when the explored part
  double sigma_ratio = 0.5;        //   exceeds this fraction of the level
  double down_budget = 0.5;        // work budget of one DownProp or UpRegion
                                   // search, in passes over the level
  size_t large_min = 100;          // a batch of at least this many updates is
                                   // large: the batch policy below applies
  bool bulk_forest = true;         // rebuild all forests at once when a large
  double bulk_ratio = 0.02;        //   batch changes more than this fraction
                                   //   of the significance numbers
  bool adaptive_batch = true;      // a large batch whose cost, predicted from
                                   // the previous large batches, exceeds that
                                   // of recomputing the significance numbers
                                   // and forests is recomputed directly
  bool batch_switch = true;        // a large batch
                                   // that has changed more than bulk_ratio of
                                   // the significance numbers stops the
                                   // incremental phases; all levels are then
                                   // recomputed at once at the end of the batch
  bool bulk_sigma = true;          // recompute all levels at once when (almost)
                                   // all of them fall back
  bool defer_recompute = true;     // a level that falls back to recomputation
                                   // is recomputed once, at the end of the
                                   // batch, and skipped by the later phases
  double fallback_ratio = 0.9;     // recompute all levels at once when at
                                   // least this fraction of levels fall back

  // ------------------------------------------------------------------ state
  Projection pr;
  PGraph G;
  vector<int> core;
  vector<vector<double>> sig;     // sig[v][k-1], k = 1..min(core, Kcap)
  vector<vector<int>> nodeOf;     // nodeOf[v][k-1]
  vector<Forest> F;               // F[k-1]
  vector<int> core_cnt;           // anchors per core value
  vector<double> w;               // index-local copy of weights (consistent
                                  // with sig during batch processing)

  // ---------------------------------------------------------------- scratch
  CoreMaint cm;
  LevelUF uf;
  Marker mkA, mkR, mkL, mkAct, mkGrp, mkInq, mkTouched, mkB1, mkB2, mkDown;
  vector<int> rdeg, lreg, down_cnt;
  vector<char> ralive;
  vector<double> rval;
  vector<LevelDirty> dirty;
  vector<int> touched;
  vector<vector<int>> seeds;                        // comp_rebuild seeds
  vector<pair<int, int>> ins_batch;                 // pending insertions
  vector<pair<pair<int, int>, int>> del_batch;      // pending deletions + K
  size_t sig_changes0 = 0;                          // ms.sigma_changes at batch start
  bool bulk_done = false;                           // sigma recomputed in bulk
  double inc_rate = -1, rb_cost = -1;               // cost prediction of large batches
  size_t entries0 = 0;                              // sigma entries at batch start
  size_t switch_limit = SIZE_MAX;                   // sigma changes that end the
  bool switch_on = false;                           //   incremental phases
  bool switched = false;                            // all levels recomputed
  bool large = false;                               // large batch
  vector<char> deferred;                            // levels to recompute at
  vector<int> deferred_list;                        //   the end of the batch
  // Run-length profiles: the representation read by HSCCI queries. The runs
  // (first level, value) of v are rl_k/rl_v[rl_off[v], rl_off[v+1]) and its
  // profile length is rl_len[v], unless v has been re-encoded after an update
  // (then ovl[rl_ovl[v]]); the overlay is merged into the base when it grows.
  struct RunList {
    int len = 0;
    vector<int> k;
    vector<double> v;
  };
  vector<uint32_t> rl_off;
  vector<int> rl_k, rl_len, rl_ovl;
  vector<double> rl_v;
  vector<RunList> ovl;
  vector<int> lvl_order;                            // core >= 1 by (w, id)
  bool lvl_order_ok = false;
  SigmaPeeler lvl_peeler;
  vector<double> lvl_out;
  double t_core_full = 0;         // time of the last full core decomposition
  uint32_t nstamp = 0;
  long long bad_adjacency = 0;    // must stay 0 (sanity counter for tests)
  bool certificates = true;       // connectivity certificates in the repair
  size_t cert_edges = 0, cert_moves = 0, cert_fail = 0, cert_merges = 0;
  double t_cert = 0, t_mark = 0, t_uf = 0, t_rebuild = 0;
  vector<int> bfa, bfb;

  // ------------------------------------------------------------- statistics
  BuildStats bs;
  MaintStats ms;
  size_t levels_rebuilt = 0, levels_repaired = 0, levels_fallback = 0, bulk_rebuilds = 0,
         switched_batches = 0, predicted_batches = 0;
  size_t core_recomputes = 0, sigma_recomputes = 0;
  // Instrumentation counters (counting only, default behavior unchanged)
  size_t down_events = 0, down_verts = 0, down_max = 0;
  size_t up_calls = 0, up_band_sum = 0, up_band_max = 0;
  size_t levels_touched_sum = 0, levels_touched_max = 0;
  size_t levels_changed_sum = 0, levels_changed_max = 0;
  vector<char> lv_touched;
  vector<char> lv_changed;
  std::function<void(const vector<pair<int, int>>&, const vector<pair<int, int>>&)> on_delta;
  double last_io_sec = 0;

  void reset_inst() {
    down_events = down_verts = down_max = 0;
    up_calls = up_band_sum = up_band_max = 0;
    levels_touched_sum = levels_touched_max = 0;
    levels_changed_sum = levels_changed_max = 0;
  }
  void mark_lv(int k) {
    if (k < 1) return;
    if ((int)lv_touched.size() < k) lv_touched.resize(k, 0);
    lv_touched[k - 1] = 1;
  }
  void mark_lv_changed(int k) {
    if (k < 1) return;
    if ((int)lv_changed.size() < k) lv_changed.resize(k, 0);
    lv_changed[k - 1] = 1;
  }

  double s(int v, int k) const {
    return (k - 1) < (int)sig[v].size() ? sig[v][k - 1] : NEG_INF;
  }
  // sigma_k(v) read from the run-length profile (binary search over the runs).
  double s_rl(int v, int k) const {
    const int* ks;
    const double* vs;
    int nr, len;
    int slot = v < (int)rl_ovl.size() ? rl_ovl[v] : -1;
    if (slot >= 0) {
      const RunList& R = ovl[slot];
      ks = R.k.data();
      vs = R.v.data();
      nr = (int)R.k.size();
      len = R.len;
    } else if (v + 1 < (int)rl_off.size()) {
      ks = rl_k.data() + rl_off[v];
      vs = rl_v.data() + rl_off[v];
      nr = (int)(rl_off[v + 1] - rl_off[v]);
      len = rl_len[v];
    } else {
      return NEG_INF;
    }
    if (k > len || nr == 0) return NEG_INF;
    int lo = 0, hi = nr;  // first run starting above k
    while (lo < hi) {
      int mid = (lo + hi) >> 1;
      if (ks[mid] <= k) lo = mid + 1;
      else hi = mid;
    }
    return vs[lo - 1];
  }
  void encode_profiles() {
    size_t n = sig.size();
    rl_off.assign(n + 1, 0);
    rl_len.assign(n, 0);
    rl_ovl.assign(n, -1);
    ovl.clear();
    rl_k.clear();
    rl_v.clear();
    for (size_t v = 0; v < n; ++v) {
      rl_off[v] = (uint32_t)rl_k.size();
      const auto& p = sig[v];
      rl_len[v] = (int)p.size();
      for (size_t i = 0; i < p.size(); ++i)
        if (i == 0 || p[i] != p[i - 1]) {
          rl_k.push_back((int)i + 1);
          rl_v.push_back(p[i]);
        }
    }
    rl_off[n] = (uint32_t)rl_k.size();
  }
  void reencode(int v) {
    if ((int)rl_ovl.size() <= v) rl_ovl.resize(v + 1, -1);
    int slot = rl_ovl[v];
    if (slot < 0) {
      slot = (int)ovl.size();
      ovl.emplace_back();
      rl_ovl[v] = slot;
    }
    RunList& R = ovl[slot];
    R.k.clear();
    R.v.clear();
    const auto& p = sig[v];
    R.len = (int)p.size();
    for (size_t i = 0; i < p.size(); ++i)
      if (i == 0 || p[i] != p[i - 1]) {
        R.k.push_back((int)i + 1);
        R.v.push_back(p[i]);
      }
  }
  // Upper bound on the new sigma_k(v) while level k is being updated: levels
  // are processed in increasing k, so sigma_{k-1} is already final, and
  // sigma_k <= sigma_{k-1} (Prop. mono) as well as sigma_k <= w.
  // Upper bound of the new sigma_k(v): min(w, sigma_{k-1}), or w alone when
  // level k-1 is deferred (its values are stale until the end of the batch).
  double capk(int v, int k) const {
    return k >= 2 && !is_deferred(k - 1) ? std::min(w[v], s(v, k - 1)) : w[v];
  }
  bool is_deferred(int k) const {
    return k >= 1 && (switched || (k <= (int)deferred.size() && deferred[k - 1]));
  }
  int levels() const { return (int)F.size(); }

  void ensure_n(int n) {
    for (int v = (int)w.size(); v < n; ++v) w.push_back(g->w[v]);
    pr.resize(n);
    G.resize(n);
    if ((int)core.size() < n) core.resize(n, 0);
    if ((int)sig.size() < n) sig.resize(n);
    if ((int)nodeOf.size() < n) nodeOf.resize(n);
    for (Marker* m : {&mkA, &mkR, &mkL, &mkAct, &mkGrp, &mkInq, &mkTouched, &mkB1, &mkB2, &mkDown})
      m->ensure(n);
    uf.ensure(n);
    cm.ensure(n);
    if ((int)rdeg.size() < n) {
      rdeg.resize(n);
      lreg.resize(n);
      down_cnt.resize(n, 0);
      ralive.resize(n);
      rval.resize(n);
    }
  }

  // ------------------------------------------------------------------ build
  void build() {
    Timer t;
    w = g->w;
    vector<int> anchors = g->vertices_of_type(P.anchor());
    pr.init(g, P);
    pr.build_all(anchors);
    bs.t_proj = t.sec();
    t.reset();
    materialize(pr, anchors, G);
    bs.t_mat = t.sec();
    t.reset();
    core_decomp(G, anchors, core);
    core_cnt.assign(1, 0);
    for (int v : anchors) add_core_cnt(core[v], +1);
    bs.t_core = t.sec();
    t_core_full = bs.t_core;
    t.reset();
    compute_all_sigma(G, w, core, anchors, Kcap, sig);
    ensure_n(g->n);
    encode_profiles();
    bs.t_sigma = t.sec();
    t.reset();
    if (with_forest) build_forests();
    bs.t_forest = t.sec();
  }

  // Rebuilds core numbers, sigma profiles and forests on an already-materialized G_P.
  void build_from_gp() {
    bs = BuildStats();
    Timer t;
    w = g->w;
    vector<int> anchors = g->vertices_of_type(P.anchor());
    core_decomp(G, anchors, core);
    core_cnt.assign(1, 0);
    for (int v : anchors) add_core_cnt(core[v], +1);
    bs.t_core = t.sec();
    t_core_full = bs.t_core;
    t.reset();
    compute_all_sigma(G, w, core, anchors, Kcap, sig);
    ensure_n(g->n);
    encode_profiles();
    bs.t_sigma = t.sec();
    t.reset();
    if (with_forest) build_forests();
    bs.t_forest = t.sec();
  }

  void add_core_cnt(int c, int d) {
    if ((int)core_cnt.size() <= c) core_cnt.resize(c + 1, 0);
    core_cnt[c] += d;
  }
  int max_level() const {
    int c = (int)core_cnt.size() - 1;
    while (c > 0 && core_cnt[c] == 0) --c;
    return std::min(c, Kcap);
  }
  size_t level_size(int k) const {
    size_t nk = 0;
    for (int c = std::max(k, 0); c < (int)core_cnt.size(); ++c) nk += core_cnt[c];
    return nk;
  }

  void build_forests() {
    int K = 0;
    for (auto& sv : sig) K = std::max(K, (int)sv.size());
    F.assign(K, Forest());
    for (int v = 0; v < (int)sig.size(); ++v) nodeOf[v].assign(sig[v].size(), -1);
    vector<vector<int>> members(K + 1);
    for (int v = 0; v < (int)sig.size(); ++v)
      for (int k = 1; k <= (int)sig[v].size(); ++k) members[k].push_back(v);
    for (int k = 1; k <= K; ++k) build_forest(k, members[k]);
  }

  // Union-find construction of the merge forest of sigma_k (Algorithm uf).
  void build_forest(int k, vector<int> L) {
    Forest& Fk = F[k - 1];
    Fk.clear();
    std::sort(L.begin(), L.end(), [&](int a, int b) {
      double sa = s(a, k), sb = s(b, k);
      return sa > sb || (sa == sb && a < b);
    });
    uf.next();
    mkAct.next();
    size_t i = 0;
    while (i < L.size()) {
      double th = s(L[i], k);
      size_t j = i;
      while (j < L.size() && s(L[j], k) == th) ++j;
      for (size_t t = i; t < j; ++t) {
        uf.make(L[t]);
        mkAct.set(L[t]);
      }
      for (size_t t = i; t < j; ++t) {
        int v = L[t];
        for (int y : G.adj[v])
          if (mkAct.test(y)) uf.unite(v, y);
      }
      make_level_nodes(Fk, k, th, L, i, j);
      i = j;
    }
  }

  // Creates one node per union-find root containing vertices L[i..j).
  void make_level_nodes(Forest& Fk, int k, double th, const vector<int>& L,
                        size_t i, size_t j) {
    mkGrp.next();
    for (size_t t = i; t < j; ++t) {
      int v = L[t];
      int r = uf.find(v);
      int X;
      if (!mkGrp.test_set(r)) {
        X = Fk.alloc(th);
        Fk.nodes[X].kids.swap(uf.pend[r]);
        uf.pend[r].clear();
        for (int c : Fk.nodes[X].kids) Fk.nodes[c].parent = X;
        uf.top[r] = X;
      } else {
        X = uf.top[r];
      }
      Fk.nodes[X].own.push_back(v);
      if ((int)nodeOf[v].size() < k) nodeOf[v].resize(k, -1);
      nodeOf[v][k - 1] = X;
    }
  }

  // Conference-version construction (recursive peeling with a connectivity
  // check after every removal batch). Produces the same forest.
  void build_forest_peel(int k, const vector<int>& members) {
    Forest& Fk = F[k - 1];
    Fk.clear();
    vector<int>& deg = rdeg;
    vector<char>& alive = ralive;
    for (int v : members) {
      alive[v] = 1;
      int c = 0;
      for (int y : G.adj[v])
        if (core[y] >= k) ++c;
      deg[v] = c;
    }
    struct Item {
      vector<int> D;
      int parent;
    };
    vector<Item> stack;
    auto split = [&](const vector<int>& D, int parent) {
      mkR.next();
      for (int v : D) {
        if (!alive[v] || mkR.test(v)) continue;
        Item it;
        it.parent = parent;
        it.D.push_back(v);
        mkR.set(v);
        for (size_t i = 0; i < it.D.size(); ++i)
          for (int y : G.adj[it.D[i]])
            if (alive[y] && !mkR.test_set(y)) it.D.push_back(y);
        stack.push_back(std::move(it));
      }
    };
    split(members, -1);
    vector<int> st;
    while (!stack.empty()) {
      Item it = std::move(stack.back());
      stack.pop_back();
      double th = INF;
      for (int v : it.D) th = std::min(th, w[v]);
      int X = Fk.alloc(th);
      Fk.nodes[X].parent = it.parent;
      if (it.parent >= 0) Fk.nodes[it.parent].kids.push_back(X);
      for (int v : it.D)
        if (w[v] == th) {
          alive[v] = 0;
          st.push_back(v);
        }
      while (!st.empty()) {
        int z = st.back();
        st.pop_back();
        Fk.nodes[X].own.push_back(z);
        if ((int)nodeOf[z].size() < k) nodeOf[z].resize(k, -1);
        nodeOf[z][k - 1] = X;
        for (int y : G.adj[z])
          if (alive[y] && --deg[y] < k) {
            alive[y] = 0;
            st.push_back(y);
          }
      }
      split(it.D, X);
    }
  }
  void build_forests_peel() {
    int K = 0;
    for (auto& sv : sig) K = std::max(K, (int)sv.size());
    F.assign(K, Forest());
    for (int v = 0; v < (int)sig.size(); ++v) nodeOf[v].assign(sig[v].size(), -1);
    vector<vector<int>> members(K + 1);
    for (int v = 0; v < (int)sig.size(); ++v)
      for (int k = 1; k <= (int)sig[v].size(); ++k) members[k].push_back(v);
    for (int k = 1; k <= K; ++k) build_forest_peel(k, members[k]);
  }

  // ---------------------------------------------------------------- queries
  // HSCI query: O(|C|).
  void query(int q, int k, vector<int>& out) const {
    out.clear();
    if (k < 1 || k > (int)nodeOf[q].size()) return;
    const Forest& Fk = F[k - 1];
    vector<int> st{nodeOf[q][k - 1]};
    while (!st.empty()) {
      int x = st.back();
      st.pop_back();
      const FNode& X = Fk.nodes[x];
      out.insert(out.end(), X.own.begin(), X.own.end());
      st.insert(st.end(), X.kids.begin(), X.kids.end());
    }
  }

  // HSCCI query: BFS over vertices with sigma_k >= sigma_k(q); neighbours from
  // the factorized projection (factorized=true) or the materialized graph.
  void query_compact(int q, int k, vector<int>& out, bool factorized) {
    out.clear();
    double th = s_rl(q, k);
    if (th == NEG_INF) return;
    mkR.next();
    mkR.set(q);
    out.push_back(q);
    vector<int> nb;
    for (size_t i = 0; i < out.size(); ++i) {
      int z = out[i];
      if (factorized) {
        pr.nbrs(z, nb);
        for (int y : nb)
          if (!mkR.test(y) && s_rl(y, k) >= th) {
            mkR.set(y);
            out.push_back(y);
          }
      } else {
        for (int y : G.adj[z])
          if (!mkR.test(y) && s_rl(y, k) >= th) {
            mkR.set(y);
            out.push_back(y);
          }
      }
    }
  }

  // ------------------------------------------------------------------ sizes
  // Serialized size (bytes) of HSCI: per node level(8)+parent(4)+2 offsets(8);
  // own/kid entries 4 each; vertex->node entries 4 each; per-vertex offset 4.
  size_t hsci_bytes() const {
    size_t b = 0;
    for (auto& Fk : F)
      for (auto& x : Fk.nodes)
        if (x.alive) b += 20 + 4 * x.own.size() + 4 * x.kids.size();
    size_t entries = 0, nv = 0;
    for (auto& v : nodeOf) {
      entries += v.size();
      if (!v.empty()) ++nv;
    }
    return b + 4 * entries + 4 * nv;
  }
  // HSCCI: run-length sigma profiles (k_start 4 + value 8 per run, 4 + 4 per
  // vertex for offset and profile length) + factorized projection (R and Anc entries, 4 bytes each,
  // plus 4-byte offsets).
  size_t profile_runs() const {
    size_t runs = 0;
    for (auto& v : sig)
      for (size_t i = 0; i < v.size(); ++i)
        if (i == 0 || v[i] != v[i - 1]) ++runs;
    return runs;
  }
  size_t hscci_bytes() const {
    size_t nv = 0;
    for (auto& v : sig)
      if (!v.empty()) ++nv;
    size_t prof = 12 * profile_runs() + 8 * nv;  // runs + offset and length
    size_t fact = 0, nr = 0, na = 0;
    for (auto& r : pr.R)
      if (!r.empty()) {
        fact += 4 * r.size();
        ++nr;
      }
    for (auto& a : pr.Anc)
      if (!a.empty()) {
        fact += 4 * a.size();
        ++na;
      }
    return prof + fact + 4 * (nr + na);
  }
  size_t projected_graph_bytes() const { return 8 * G.m + 4 * core.size(); }
  size_t sigma_entries() const {
    size_t e = 0;
    for (auto& v : sig) e += v.size();
    return e;
  }

  // ------------------------------------------------------------ maintenance
  void set_sig(int v, int k, double val) {
    if ((int)sig[v].size() < k) sig[v].resize(k, NEG_INF);
    double old = sig[v][k - 1];
    if (old == val) return;
    mark_lv(k);
    mark_lv_changed(k);
    if (with_forest) {  // the old values are only needed by the forest repair
      if ((int)dirty.size() < k) dirty.resize(k);
      dirty[k - 1].old.emplace(v, old);
    }
    sig[v][k - 1] = val;
    ++ms.sigma_changes;
    if (switch_on && !switched && ms.sigma_changes - sig_changes0 > switch_limit) {
      // The batch is large: stop the incremental phases and recompute every
      // level once at the end of the batch.
      switched = true;
      ++switched_batches;
      for (int j = 1; j <= max_level(); ++j) fallback_level(j);
    }
    touch(v);
  }
  void touch(int v) {
    if (!mkTouched.test_set(v)) touched.push_back(v);
  }
  void note_edge(int k, int a, int b) {
    mark_lv(k);
    mark_lv_changed(k);
    if (!with_forest) return;
    if ((int)dirty.size() < k) dirty.resize(k);
    dirty[k - 1].edges.push_back({a, b});
  }
  size_t work_budget(int k) const {
    if (!hybrid_sigma || comp_rebuild) return SIZE_MAX;
    size_t nk = level_size(k), na = std::max<size_t>(1, level_size(1));
    return (size_t)(down_budget * nk * (2.0 * G.m / na + 1)) + (down_budget > 0 ? 1024 : 0);
  }
  // Charges work to one DownProp or UpRegion search of level k (counter
  // `work`); false once it exceeds the budget (the caller then falls back to
  // recomputation).
  bool charge(int k, size_t& work, size_t units) {
    work += units;
    return work <= work_budget(k);
  }

  // Hybrid fallback of a phase: recompute level k. With deferral the level is
  // recomputed once after the last phase of the batch (on the final graph and
  // weights) and the remaining phases skip it.
  void fallback_level(int k) {
    if (!defer_recompute || comp_rebuild) {
      recompute_level(k);
      return;
    }
    if ((int)deferred.size() < k) deferred.resize(k, 0);
    if (!deferred[k - 1]) {
      deferred[k - 1] = 1;
      deferred_list.push_back(k);
    }
  }
  void flush_deferred() {
    switch_on = false;  // no switch while levels are being recomputed
    if (deferred_list.empty() && !switched) return;
    Timer t;
    std::sort(deferred_list.begin(), deferred_list.end());
    int K = max_level();
    if (switched ||
        (bulk_sigma && large && K > 0 && (double)deferred_list.size() + 1e-12 >= fallback_ratio * (double)K))
      recompute_all();
    else
      for (int k : deferred_list) recompute_level(k);
    for (int k : deferred_list) deferred[k - 1] = 0;
    deferred_list.clear();
    ms.t_sigma += t.sec();
  }

  // Recomputes all significance numbers at once (as in the construction);
  // the forests and profiles are then rebuilt in bulk as well.
  void recompute_all() {
    vector<int> anchors = g->vertices_of_type(P.anchor());
    vector<vector<double>> ns;
    compute_all_sigma(G, w, core, anchors, Kcap, ns);
    if (ns.size() < sig.size()) ns.resize(sig.size());
    size_t ch = 0;
    for (size_t v = 0; v < sig.size(); ++v) {
      const auto &a = sig[v], &b = ns[v];
      size_t m = std::max(a.size(), b.size());
      for (size_t i = 0; i < m; ++i) {
        double x = i < a.size() ? a[i] : NEG_INF, y = i < b.size() ? b[i] : NEG_INF;
        if (x != y) {
          ++ch;
          mark_lv_changed((int)i + 1);
        }
      }
      if (nodeOf[v].size() > b.size()) nodeOf[v].resize(b.size());
    }
    ms.sigma_changes += ch;
    sig.swap(ns);
    for (int j = 1; j <= max_level(); ++j) mark_lv(j);
    sigma_recomputes += max_level();
    bulk_done = true;
  }

  // Recomputes sigma_k of one level from scratch (hybrid fallback).
  void recompute_level(int k) {
    mark_lv(k);
    if (!lvl_order_ok) {
      lvl_order.clear();
      for (int v = 0; v < (int)core.size(); ++v)
        if (core[v] >= 1) lvl_order.push_back(v);
      std::sort(lvl_order.begin(), lvl_order.end(), [&](int a, int b) {
        return w[a] < w[b] || (w[a] == w[b] && a < b);
      });
      lvl_order_ok = true;
    }
    vector<int> mem;
    for (int v : lvl_order)
      if (core[v] >= k) mem.push_back(v);
    if (lvl_out.size() < G.adj.size()) lvl_out.resize(G.adj.size());
    lvl_peeler.run(G, w, core, mem, k, lvl_out);
    for (int v : mem) set_sig(v, k, lvl_out[v]);
    for (int v : touched)
      if (core[v] < k && s(v, k) > NEG_INF) set_sig(v, k, NEG_INF);
    ms.region += mem.size();
    ++sigma_recomputes;
  }

  // Greatest-fixpoint recomputation on region R (all members of the new
  // k-core), with sigma fixed outside R and cap U(z) = min(capk(z), cap).
  // Values only increase, so z cannot fall below its old value s0(z): the
  // supports of z are counted from level s0(z) on, a kill of z is deferred to
  // s0(z) (a "check" event), and only boundary neighbours whose value lies in
  // [s0(z), U(z)) generate events.
  void restricted_peel(int k, const vector<int>& R, double cap) {
    // mkR marks R. Event types at equal value: 0 support lost, 1 check, 2 cap.
    struct Ev {
      double v;
      int type, z;
      bool operator<(const Ev& o) const {
        return v < o.v || (v == o.v && type < o.type);
      }
    };
    vector<Ev> evs;
    evs.reserve(3 * R.size());
    for (int z : R) {
      double s0 = s(z, k);
      double U = std::min(capk(z, k), cap);
      int d = 0;
      for (int y : G.adj[z]) {
        if (mkR.test(y)) {
          ++d;
        } else {
          double sy = s(y, k);
          if (sy > NEG_INF && sy >= s0) {
            ++d;
            if (sy < U) evs.push_back({sy, 0, z});
          }
        }
      }
      rdeg[z] = d;
      ralive[z] = 1;
      rval[z] = s0;  // old value (lower bound) until the kill
      if (s0 > NEG_INF) evs.push_back({s0, 1, z});
      evs.push_back({U, 2, z});
    }
    std::sort(evs.begin(), evs.end());
    vector<int> st;
    // New members (s0 = -inf) are checked immediately.
    for (int z : R)
      if (rval[z] == NEG_INF && rdeg[z] < k) {
        ralive[z] = 0;
        st.push_back(z);  // value stays -inf (cannot happen for members)
      }
    size_t i = 0;
    while (i < evs.size() || !st.empty()) {
      double th = st.empty() ? evs[i].v : NEG_INF;
      if (st.empty()) {
        while (i < evs.size() && evs[i].v == th) {
          const Ev& e = evs[i++];
          int z = e.z;
          if (!ralive[z]) continue;
          if (e.type == 0) {
            if (--rdeg[z] < k && th >= rval[z]) {
              ralive[z] = 0;
              rval[z] = th;
              st.push_back(z);
            }
          } else if (e.type == 1) {
            if (rdeg[z] < k) {
              ralive[z] = 0;
              rval[z] = th;
              st.push_back(z);
            }
          } else {
            ralive[z] = 0;
            rval[z] = th;
            st.push_back(z);
          }
        }
      }
      while (!st.empty()) {
        int z = st.back();
        st.pop_back();
        double tz = rval[z];
        for (int y : G.adj[z])
          if (mkR.test(y) && ralive[y] && --rdeg[y] < k && tz >= rval[y]) {
            ralive[y] = 0;
            rval[y] = tz;
            st.push_back(y);
          }
      }
    }
    for (int z : R) set_sig(z, k, rval[z]);
  }

  // UpRegion: candidates are members of the new k-core whose old sigma lies
  // in [lo, cap) and below their cap, reachable from seeds. Candidates that
  // cannot gather k supporters above their current value are evicted.
  void up_region(int k, const vector<int>& seedv, double lo, double cap) {
    if (is_deferred(k)) return;
    mark_lv(k);
    auto inband = [&](int y) {
      if (core[y] < k) return false;
      double sy = s(y, k);
      return sy >= lo && sy < cap && sy < capk(y, k);
    };
    mkR.next();
    vector<int> R;
    for (int z : seedv)
      if (!mkR.test(z) && inband(z)) {
        mkR.set(z);
        R.push_back(z);
      }
    size_t work = 0;
    for (size_t i = 0; i < R.size(); ++i) {
      if (switched) return;  // all levels are recomputed at the end of the batch
      if (!charge(k, work, G.adj[R[i]].size() + 1)) {
        ++up_calls;
        up_band_sum += R.size();
        if (R.size() > up_band_max) up_band_max = R.size();
        fallback_level(k);
        return;
      }
      for (int y : G.adj[R[i]])
        if (!mkR.test(y) && inband(y)) {
          mkR.set(y);
          R.push_back(y);
        }
    }
    ++up_calls;
    up_band_sum += R.size();
    if (R.size() > up_band_max) up_band_max = R.size();
    if (R.empty()) return;
    ms.region += R.size();
    // eviction: c(z) = |{y in N(z): y in R or sigma(y) > sigma(z)}|
    vector<int> q;
    for (int z : R) {
      double sz = s(z, k);
      int c = 0;
      for (int y : G.adj[z])
        if (mkR.test(y) || s(y, k) > sz) ++c;
      rdeg[z] = c;
      ralive[z] = 1;
      if (c < k) q.push_back(z);
    }
    size_t evicted = 0;
    while (!q.empty()) {
      int z = q.back();
      q.pop_back();
      if (!ralive[z]) continue;
      ralive[z] = 0;
      ++evicted;
      double sz = s(z, k);
      for (int y : G.adj[z])
        if (mkR.test(y) && ralive[y] && !(sz > s(y, k)) && --rdeg[y] < k)
          q.push_back(y);
    }
    if (evicted) {
      vector<int> R2;
      R2.reserve(R.size() - evicted);
      for (int z : R)
        if (ralive[z]) R2.push_back(z);
      mkR.next();
      for (int z : R2) mkR.set(z);
      R.swap(R2);
      if (R.empty()) return;
    }
    if (hybrid_sigma && !comp_rebuild && R.size() > sigma_ratio * level_size(k)) {
      fallback_level(k);
      return;
    }
    restricted_peel(k, R, cap);
  }

  // DownProp: downward chaotic iteration of F_k from the current values (a
  // pre-fixpoint). Returns false if the work exceeded the hybrid budget.
  bool sig_down(int k, const vector<int>& seedv) {
    vector<int> q, lowered;
    mkInq.next();
    mkDown.next();
    auto flush_inst = [&]() {
      for (int v : lowered) {
        down_events += down_cnt[v];
        ++down_verts;
        if ((size_t)down_cnt[v] > down_max) down_max = (size_t)down_cnt[v];
      }
    };
    for (int z : seedv)
      if (s(z, k) > NEG_INF && !mkInq.test_set(z)) q.push_back(z);
    vector<double> vals;
    size_t head = 0, work = 0;
    while (head < q.size()) {
      int z = q[head++];
      mkInq.unset(z);
      double cur = s(z, k);
      if (cur == NEG_INF) continue;
      vals.clear();
      if (switched) {
        flush_inst();
        return true;  // all levels are recomputed at the end of the batch
      }
      if (!charge(k, work, G.adj[z].size() + 1)) {
        flush_inst();
        return false;
      }
      for (int y : G.adj[z]) {
        double sy = s(y, k);
        if (sy > NEG_INF) vals.push_back(sy);
      }
      double f;
      if ((int)vals.size() < k) {
        f = NEG_INF;
      } else {
        std::nth_element(vals.begin(), vals.begin() + (k - 1), vals.end(),
                         std::greater<double>());
        f = std::min(w[z], vals[k - 1]);
      }
      if (f < cur) {
        if (!mkDown.test_set(z)) {
          down_cnt[z] = 1;
          lowered.push_back(z);
        } else {
          ++down_cnt[z];
        }
        set_sig(z, k, f);
        ++ms.region;
        for (int y : G.adj[z]) {
          double sy = s(y, k);
          if (sy > f && sy <= cur && !mkInq.test_set(y)) q.push_back(y);
        }
      }
      if (head > 4096 && head * 2 > q.size()) {
        q.erase(q.begin(), q.begin() + head);
        head = 0;
      }
    }
    flush_inst();
    return true;
  }
  void down_level(int k, const vector<int>& seedv) {
    if (is_deferred(k)) return;
    mark_lv(k);
    if (!sig_down(k, seedv)) fallback_level(k);
  }

  // comp_rebuild baseline: seeds whose k-core components are recomputed.
  void seed(int k, int v) {
    if ((int)seeds.size() < k) seeds.resize(k);
    seeds[k - 1].push_back(v);
  }
  void seed_nbhd(int K, int v) {
    for (int k = 1; k <= K; ++k) {
      seed(k, v);
      for (int y : G.adj[v]) seed(k, y);
    }
  }

  // Applies the projected edge changes of one phase to G. Core numbers are
  // maintained edge by edge until that has cost as much as one full core
  // decomposition; then the remaining edges are applied and the core numbers
  // are recomputed from scratch.
  void edge_phase(const vector<pair<int, int>>& E, bool ins) {
    if (E.empty()) return;
    Timer tp;
    bool full = false;
    double budget = (adaptive_core && !comp_rebuild) ? t_core_full : INF;
    for (auto [a, b] : E) {
      if (!full && tp.sec() > budget) full = true;
      if (ins) p_insert(a, b, !full);
      else p_delete(a, b, !full);
    }
    if (full) recompute_cores();
    lvl_order_ok = false;
  }
  void recompute_cores() {
    Timer t;
    vector<int> anchors = g->vertices_of_type(P.anchor());
    vector<int> old = core;
    core_decomp(G, anchors, core);
    for (int v = 0; v < (int)core.size(); ++v)
      if (core[v] != old[v]) {
        add_core_cnt(old[v], -1);
        add_core_cnt(core[v], +1);
        touch(v);
      }
    t_core_full = t.sec();
    ms.t_core += t_core_full;
    ++core_recomputes;
  }

  // Inserts a projected edge: core maintenance now, sigma later (per level,
  // once per batch, see flush_insertions).
  void p_insert(int a, int b, bool core_inc = true) {
    if (!G.add(a, b)) return;
    Timer t;
    vector<int> up;
    if (core_inc) up = cm.insert(G, core, a, b);
    for (int z : up) {
      add_core_cnt(core[z] - 1, -1);
      add_core_cnt(core[z], +1);
      touch(z);
    }
    ms.t_core += t.sec();
    t.reset();
    if (comp_rebuild) {
      int K = std::min(std::max(core[a], core[b]), Kcap);
      for (int k = 1; k <= std::min(std::min(core[a], core[b]), Kcap); ++k)
        note_edge(k, a, b);
      seed_nbhd(K, a);
      seed_nbhd(K, b);
      for (int z : up) seed_nbhd(std::min(core[z], Kcap), z);
      ms.t_sigma += t.sec();
      return;
    }
    ins_batch.push_back({a, b});
    ms.t_sigma += t.sec();
  }

  // Batch band lemma: for the inserted edges whose endpoints are both in the
  // new k-core, changed vertices have old sigma in [min theta0, max W).
  void flush_insertions() {
    if (ins_batch.empty()) return;
    Timer t;
    int K = 0;
    for (auto [a, b] : ins_batch) K = std::max(K, std::min(std::min(core[a], core[b]), Kcap));
    vector<int> seedsK;
    for (int k = 1; k <= K; ++k) {
      double lo = INF, cap = NEG_INF;
      seedsK.clear();
      for (auto [a, b] : ins_batch) {
        if (std::min(core[a], core[b]) < k) continue;
        note_edge(k, a, b);
        double th0 = std::min(s(a, k), s(b, k));
        double W = std::min(w[a], w[b]);
        if (!(th0 < W)) continue;  // this edge cannot raise anything
        lo = std::min(lo, th0);
        cap = std::max(cap, W);
        seedsK.push_back(a);
        seedsK.push_back(b);
      }
      if (!seedsK.empty() && lo < cap) up_region(k, seedsK, lo, cap);
    }
    ins_batch.clear();
    ms.t_sigma += t.sec();
  }

  // Deletes a projected edge: core maintenance now, sigma later (per level,
  // once per batch, see flush_deletions).
  void p_delete(int a, int b, bool core_inc = true) {
    if (!G.remove(a, b)) return;
    Timer t;
    // Levels at which the edge lay inside the k-core at the start of the
    // batch: sigma is updated lazily, so the sizes of the sigma vectors still
    // reflect the pre-batch core numbers (capped at Kcap).
    int K = (int)std::min(sig[a].size(), sig[b].size());
    int Kmax = (int)std::max(sig[a].size(), sig[b].size());
    vector<int> down;
    if (core_inc) down = cm.remove(G, core, a, b);
    for (int z : down) {
      add_core_cnt(core[z] + 1, -1);
      add_core_cnt(core[z], +1);
      touch(z);
    }
    ms.t_core += t.sec();
    t.reset();
    if (comp_rebuild) {
      for (int k = 1; k <= K; ++k) note_edge(k, a, b);
      seed_nbhd(Kmax, a);
      seed_nbhd(Kmax, b);
      for (int z : down) seed_nbhd(std::min(core[z] + 1, Kcap), z);
      ms.t_sigma += t.sec();
      return;
    }
    del_batch.push_back({{a, b}, K});
    ms.t_sigma += t.sec();
  }

  // All deletions of the batch are in G: the old sigma is a pre-fixpoint of
  // the new operator and only endpoints violate it, so one DownProp per level.
  void flush_deletions() {
    if (del_batch.empty()) return;
    Timer t;
    int K = 0;
    for (auto& [e, kk] : del_batch) K = std::max(K, kk);
    vector<int> seedsK;
    for (int k = 1; k <= K; ++k) {
      seedsK.clear();
      for (auto& [e, kk] : del_batch)
        if (kk >= k) {
          note_edge(k, e.first, e.second);
          seedsK.push_back(e.first);
          seedsK.push_back(e.second);
        }
      if (!seedsK.empty()) down_level(k, seedsK);
    }
    del_batch.clear();
    ms.t_sigma += t.sec();
  }

  // Significance changes of a batch: all decreases with one DownProp per
  // level, then all increases with one UpRegion per level. For the increases,
  // every changed vertex of the k-core is a seed and the band is
  // [min old, max new) over them (Lemma winc with several vertices).
  void weight_batch(const ChangeSet& cs) {
    if (cs.wchg.empty()) return;
    Timer t;
    std::unordered_map<int, pair<double, double>> fin;  // v -> (before, after)
    vector<int> order;
    for (auto& [v, ow, nw] : cs.wchg) {
      (void)ow;
      if (g->type[v] != P.anchor()) continue;
      auto it = fin.find(v);
      if (it == fin.end()) {
        fin.emplace(v, pair<double, double>(w[v], nw));
        order.push_back(v);
      } else {
        it->second.second = nw;
      }
    }
    vector<int> dec, inc;
    for (int v : order) {
      auto [a, b] = fin[v];
      if (!g->alive[v] || core[v] < 1) {
        w[v] = b;
        continue;
      }
      if (b < a) dec.push_back(v);
      else if (b > a) inc.push_back(v);
    }
    vector<int> sd;
    if (!dec.empty()) {
      for (int v : dec) w[v] = fin[v].second;
      lvl_order_ok = false;
      int K = 0;
      for (int v : dec) K = std::max(K, std::min(core[v], Kcap));
      for (int k = 1; k <= K; ++k) {
        sd.clear();
        for (int v : dec)
          if (s(v, k) > w[v]) sd.push_back(v);
        if (!sd.empty()) down_level(k, sd);
      }
    }
    if (!inc.empty()) {
      for (int v : inc) w[v] = fin[v].second;
      lvl_order_ok = false;
      int K = 0;
      for (int v : inc) K = std::max(K, std::min(core[v], Kcap));
      for (int k = 1; k <= K; ++k) {
        sd.clear();
        double lo = INF, cap = NEG_INF;
        for (int v : inc)
          if (core[v] >= k) {
            sd.push_back(v);
            lo = std::min(lo, fin[v].first);
            cap = std::max(cap, fin[v].second);
          }
        if (!sd.empty()) up_region(k, sd, lo, cap);
      }
    }
    ms.t_sigma += t.sec();
  }

  // Single significance change (used by the comp_rebuild baseline).
  void weight_change(int z, double oldw, double neww) {
    if (oldw == neww) return;
    Timer t;
    int K = std::min(core[z], Kcap);
    if (comp_rebuild) {
      seed_nbhd(K, z);
      ms.t_sigma += t.sec();
      return;
    }
    for (int k = 1; k <= K; ++k) {
      double sz = s(z, k);
      if (neww < oldw) {
        if (sz > neww) down_level(k, vector<int>{z});
      } else {
        if (sz == oldw) up_region(k, vector<int>{z}, oldw, neww);
      }
    }
    ms.t_sigma += t.sec();
  }

  // Baseline: recompute sigma_k on every k-core component that contains a
  // seed (seeds include the 1-hop neighbourhood of every change).
  void recompute_seeded_components() {
    SigmaPeeler pe;
    vector<double> out(G.adj.size(), NEG_INF);
    for (int k = 1; k <= (int)seeds.size(); ++k) {
      auto& S = seeds[k - 1];
      if (S.empty()) continue;
      mkR.next();
      vector<int> comp;
      for (int v : S) {
        if (core[v] < k) {
          if (s(v, k) > NEG_INF) set_sig(v, k, NEG_INF);
          continue;
        }
        if (mkR.test_set(v)) continue;
        comp.clear();
        comp.push_back(v);
        for (size_t i = 0; i < comp.size(); ++i)
          for (int y : G.adj[comp[i]])
            if (core[y] >= k && !mkR.test_set(y)) comp.push_back(y);
        std::sort(comp.begin(), comp.end(), [&](int a, int b) {
          return w[a] < w[b] || (w[a] == w[b] && a < b);
        });
        pe.run(G, w, core, comp, k, out);
        for (int z : comp) set_sig(z, k, out[z]);
        ms.region += comp.size();
      }
      S.clear();
    }
  }

  // Maintains only the factorized projection pr, projected graph G and weights w
  // (used by the index-only rebuild baseline rebuild_idx).
  void update_proj_only(const ChangeSet& cs) {
    ensure_n(g->n);
    for (auto& [v, ow, nw] : cs.wchg) {
      (void)ow;
      if (g->type[v] == P.anchor()) w[v] = nw;
    }
    mkA.next();
    vector<int> A, tmp;
    auto addA = [&](int u) {
      if (!mkA.test_set(u)) A.push_back(u);
    };
    const int h = P.h();
    for (auto [a, b] : cs.edges) {
      for (int dir = 0; dir < 2; ++dir) {
        int x = dir ? b : a, y = dir ? a : b;
        for (int i = 1; i <= h; ++i)
          if (g->type[x] == P.t[i - 1] && g->type[y] == P.t[i]) {
            pr.backward(x, i - 1, tmp);
            for (int u : tmp) addA(u);
          }
      }
    }
    for (int v : cs.new_vertices)
      if (g->type[v] == P.anchor()) addA(v);
    for (int v : cs.del_vertices)
      if (g->type[v] == P.anchor()) addA(v);
    vector<int> Rn;
    for (int u : A) {
      if (g->alive[u]) pr.forward(u, Rn);
      else Rn.clear();
      const vector<int>& Ro = pr.R[u];
      size_t i = 0, j = 0;
      while (i < Ro.size() || j < Rn.size()) {
        if (j == Rn.size() || (i < Ro.size() && Ro[i] < Rn[j])) {
          sv_erase(pr.Anc[Ro[i]], u);
          ++i;
        } else if (i == Ro.size() || Rn[j] < Ro[i]) {
          sv_insert(pr.Anc[Rn[j]], u);
          ++j;
        } else {
          ++i;
          ++j;
        }
      }
      pr.R[u] = Rn;
    }
    vector<pair<int, int>> dins, ddel;
    vector<int> Nn;
    for (int u : A) {
      if (g->alive[u]) pr.nbrs(u, Nn);
      else Nn.clear();
      const vector<int>& No = G.adj[u];
      size_t i = 0, j = 0;
      while (i < No.size() || j < Nn.size()) {
        if (j == Nn.size() || (i < No.size() && No[i] < Nn[j])) {
          int v = No[i++];
          if (!mkA.test(v) || u < v) ddel.push_back({u, v});
        } else if (i == No.size() || Nn[j] < No[i]) {
          int v = Nn[j++];
          if (!mkA.test(v) || u < v) dins.push_back({u, v});
        } else {
          ++i;
          ++j;
        }
      }
    }
    for (auto [a, b] : ddel) G.remove(a, b);
    for (auto [a, b] : dins) G.add(a, b);
  }

  // Applies a batch of HIN changes (already applied to *g).
  void update(const ChangeSet& cs) {
    ensure_n(g->n);
    ++ms.batches;
    lv_touched.assign(max_level() + 2, 0);
    lv_changed.assign(max_level() + 2, 0);
    sig_changes0 = ms.sigma_changes;
    bulk_done = false;
    entries0 = 0;
    for (int k = 1; k <= max_level(); ++k) entries0 += level_size(k);
    switched = false;
    const bool policy = hybrid_sigma && !comp_rebuild && defer_recompute;
    const size_t nupd = std::max<size_t>(
        1, cs.edges.size() + cs.wchg.size() + cs.new_vertices.size() + cs.del_vertices.size());
    large = policy && nupd >= large_min;
    // Batch switch (large batches only): stop the incremental phases once the
    // batch has changed more than bulk_ratio of the significance numbers.
    switch_on = large && batch_switch;
    switch_limit = switch_on ? (size_t)(bulk_ratio * entries0) : SIZE_MAX;
    // Cost prediction (large batches only): if the cost per update of the
    // previous large batches, scaled to this batch, exceeds the cost of
    // recomputing the significance numbers and forests, recompute them directly.
    bool forced = false;
    if (large && adaptive_batch) {
      if (rb_cost < 0) rb_cost = bs.t_sigma + (with_forest ? bs.t_forest : 0);
      if (inc_rate >= 0 && inc_rate * nupd > rb_cost) {
        switched = forced = true;
        ++predicted_batches;
      }
    }
    const double ts0 = ms.t_sigma, tf0 = ms.t_forest;
    for (auto& d : dirty) d.clear();
    touched.clear();
    mkTouched.next();
    Timer t;
    // 1. affected anchors (Algorithm delta)
    mkA.next();
    vector<int> A, tmp;
    auto addA = [&](int u) {
      if (!mkA.test_set(u)) A.push_back(u);
    };
    const int h = P.h();
    for (auto [a, b] : cs.edges) {
      for (int dir = 0; dir < 2; ++dir) {
        int x = dir ? b : a, y = dir ? a : b;
        for (int i = 1; i <= h; ++i)
          if (g->type[x] == P.t[i - 1] && g->type[y] == P.t[i]) {
            pr.backward(x, i - 1, tmp);
            for (int u : tmp) addA(u);
          }
      }
    }
    for (int v : cs.new_vertices)
      if (g->type[v] == P.anchor()) addA(v);
    for (int v : cs.del_vertices)
      if (g->type[v] == P.anchor()) addA(v);
    ms.affected_anchors += A.size();
    // 2. refresh R and Anc
    vector<int> Rn;
    for (int u : A) {
      if (g->alive[u]) pr.forward(u, Rn);
      else Rn.clear();
      const vector<int>& Ro = pr.R[u];
      size_t i = 0, j = 0;
      while (i < Ro.size() || j < Rn.size()) {
        if (j == Rn.size() || (i < Ro.size() && Ro[i] < Rn[j])) {
          sv_erase(pr.Anc[Ro[i]], u);
          ++i;
        } else if (i == Ro.size() || Rn[j] < Ro[i]) {
          sv_insert(pr.Anc[Rn[j]], u);
          ++j;
        } else {
          ++i;
          ++j;
        }
      }
      pr.R[u] = Rn;
    }
    // 3. projected-edge delta (every changed edge has an endpoint in A)
    vector<pair<int, int>> dins, ddel;
    vector<int> Nn;
    for (int u : A) {
      if (g->alive[u]) pr.nbrs(u, Nn);
      else Nn.clear();
      const vector<int>& No = G.adj[u];
      size_t i = 0, j = 0;
      while (i < No.size() || j < Nn.size()) {
        if (j == Nn.size() || (i < No.size() && No[i] < Nn[j])) {
          int v = No[i++];
          if (!mkA.test(v) || u < v) ddel.push_back({u, v});
        } else if (i == No.size() || Nn[j] < No[i]) {
          int v = Nn[j++];
          if (!mkA.test(v) || u < v) dins.push_back({u, v});
        } else {
          ++i;
          ++j;
        }
      }
    }
    ms.dE_ins += dins.size();
    ms.dE_del += ddel.size();
    ms.t_delta += t.sec();
    last_io_sec = 0;
    if (on_delta) {
      Timer tio;
      on_delta(ddel, dins);
      last_io_sec = tio.sec();
    }
    // 4. significance first (old graph), then deletions, then insertions
    if (comp_rebuild) {
      for (auto& [v, ow, nw] : cs.wchg) {
        (void)ow;
        if (g->type[v] != P.anchor()) continue;
        double cur = w[v];
        w[v] = nw;
        if (g->alive[v]) weight_change(v, cur, nw);
      }
    } else {
      weight_batch(cs);
    }
    edge_phase(ddel, false);
    flush_deletions();
    edge_phase(dins, true);
    flush_insertions();
    flush_deferred();
    if (comp_rebuild) {
      Timer t2;
      recompute_seeded_components();
      ms.t_sigma += t2.sec();
    }
    // 5. repair forests, then trim per-vertex vectors
    t.reset();
    bool bulk = false;
    if (with_forest && bulk_forest && hybrid_forest && !comp_rebuild) {
      // Batch-level switch: if the batch changed more than a fraction
      // bulk_ratio of all significance numbers, rebuild all forests at once
      // instead of repairing them level by level.
      size_t entries = 0;
      for (int k = 1; k <= max_level(); ++k) entries += level_size(k);
      bulk = bulk_done || (large && ms.sigma_changes - sig_changes0 > bulk_ratio * entries);
    }
    if (bulk) {
      for (int v : touched) {
        size_t want = (size_t)std::min(core[v], Kcap);
        if (sig[v].size() > want) sig[v].resize(want);
      }
      Timer trb;
      build_forests();
      t_rebuild += trb.sec();
      levels_rebuilt += F.size();
      ++bulk_rebuilds;
    } else if (with_forest) {
      int Knew = max_level();
      int Kold = (int)F.size();
      if ((int)F.size() < Knew) F.resize(Knew);
      if ((int)dirty.size() < (int)F.size()) dirty.resize(F.size());
      for (int k = 1; k <= Knew; ++k)
        if (!dirty[k - 1].empty()) repair_level(k);
      for (int k = Kold; k > Knew; --k) F.pop_back();
    }
    for (int v : touched) {
      size_t want = (size_t)std::min(core[v], Kcap);
      if (sig[v].size() > want) sig[v].resize(want);
      if (nodeOf[v].size() > want) nodeOf[v].resize(want);
    }
    ms.t_forest += t.sec();
    // 6. re-encode the run-length profiles of the touched vertices
    t.reset();
    if (bulk_done) {
      encode_profiles();
    } else {
      for (int v : touched) reencode(v);
      if (ovl.size() > std::max<size_t>(4096, sig.size() / 16)) encode_profiles();
    }
    ms.t_sigma += t.sec();
    if (large && adaptive_batch) {
      double c = (ms.t_sigma - ts0) + (ms.t_forest - tf0);
      if (forced) {
        rb_cost = 0.5 * rb_cost + 0.5 * c;  // measured recomputation
        inc_rate *= 0.9;                    // retry incremental maintenance later
      } else {
        double r = c / nupd;                // measured cost per update
        inc_rate = inc_rate < 0 ? r : 0.5 * inc_rate + 0.5 * r;
      }
    }
    size_t lvt = 0;
    for (char ch : lv_touched) lvt += (ch != 0);
    levels_touched_sum += lvt;
    if (lvt > levels_touched_max) levels_touched_max = lvt;
    size_t lvc = 0;
    for (char ch : lv_changed) lvc += (ch != 0);
    levels_changed_sum += lvc;
    if (lvc > levels_changed_max) levels_changed_max = lvc;
  }

  // Root of the clean block containing clean member d at level k. Block roots
  // are memoized before the rebuild, so the climb stops at them even after
  // they have been adopted by new nodes. Returns -1 if d lies in an untouched
  // tree.
  int block_of(Forest& Fk, int d, int k) {
    int x = nodeOf[d][k - 1];
    vector<int> path;
    int res = -1;
    while (true) {
      FNode& X = Fk.nodes[x];
      if (X.bst == nstamp) {
        res = X.broot;
        break;
      }
      path.push_back(x);
      int p = X.parent;
      if (p == -1) {
        res = -1;
        break;
      }
      x = p;
    }
    for (int y : path) {
      Fk.nodes[y].bst = nstamp;
      Fk.nodes[y].broot = res;
    }
    return res;
  }

  // Edge insertion between two vertices whose values do not change: merges
  // the root paths of their nodes at levels <= th = min(values), like the
  // merge step of a sorted-list merge. Nodes of equal level are fused; the
  // walk stops where the paths meet. Exact for the merge forest of the
  // current values on the graph with the edge.
  void set_parent(Forest& Fk, int c, int p) {
    FNode& C = Fk.nodes[c];
    if (C.parent == p) return;
    if (C.parent != -1) {
      auto& ks = Fk.nodes[C.parent].kids;
      ks.erase(std::find(ks.begin(), ks.end(), c));
    }
    C.parent = p;
    if (p != -1) Fk.nodes[p].kids.push_back(c);
  }
  void path_merge(Forest& Fk, int k, int pa, int pb, double th) {
    // top(x, up): the highest node of level <= th on the root path of x;
    // `up` is the node just above it on the path (level > th), if any. In the
    // merged forest, both `up` nodes hang below the first node of the
    // merged chain.
    auto top = [&](int x, int& up) {
      up = -1;
      while (x != -1 && Fk.nodes[x].level > th) {
        up = x;
        x = Fk.nodes[x].parent;
      }
      return x;
    };
    int ua, ub;
    int x = top(pa, ua), y = top(pb, ub);
    if (x == y && x != -1) return;  // already connected at level th
    int pend[2] = {ua, ub};
    auto attach = [&](int p) {
      for (int& c : pend)
        if (c != -1) {
          set_parent(Fk, c, p);
          c = -1;
        }
    };
    while (x != y) {
      int pick;
      if (y == -1 || (x != -1 && Fk.nodes[x].level > Fk.nodes[y].level)) {
        pick = x;
        x = Fk.nodes[x].parent;
      } else if (x == -1 || Fk.nodes[y].level > Fk.nodes[x].level) {
        pick = y;
        y = Fk.nodes[y].parent;
      } else {  // equal levels: fuse the smaller node into the larger one
        int nx = Fk.nodes[x].parent, ny = Fk.nodes[y].parent;
        int big = x, small = y;
        if (Fk.nodes[y].own.size() + Fk.nodes[y].kids.size() >
            Fk.nodes[x].own.size() + Fk.nodes[x].kids.size())
          std::swap(big, small);
        for (int v : Fk.nodes[small].own) nodeOf[v][k - 1] = big;
        auto& bo = Fk.nodes[big].own;
        bo.insert(bo.end(), Fk.nodes[small].own.begin(), Fk.nodes[small].own.end());
        vector<int> sk = Fk.nodes[small].kids;
        for (int c : sk) set_parent(Fk, c, big);
        set_parent(Fk, small, -1);
        Fk.release(small);
        for (int& c : pend)
          if (c == small) c = big;
        pick = big;
        x = nx;
        y = ny;
      }
      attach(pick);
      pend[0] = pick;
    }
    attach(x);  // x == y: common ancestor, or -1 (the chain becomes a tree)
  }

  // Connectivity certificate: are a and b connected in the current projected
  // graph restricted to vertices with sigma_k >= th? Bidirectional BFS that
  // expands the smaller frontier; false if a side is exhausted or the budget
  // (neighbour inspections) runs out.
  // With `stable` (the dirty record of the level), internal path vertices
  // must be at or above th both before and after the batch, and the edges in
  // `excl` (the inserted edges of the level) are not used: the path then
  // existed before the batch and still exists after it.
  bool cert_connected(int k, int a, int b, double th, long long& budget, int skipv = -1,
                      const std::unordered_set<long long>* excl = nullptr,
                      const LevelDirty* stable = nullptr) {
    if (a == b) return true;
    mkB1.next();
    mkB2.next();
    bfa.assign(1, a);
    bfb.assign(1, b);
    mkB1.set(a);
    mkB2.set(b);
    size_t ia = 0, ib = 0;
    while (ia < bfa.size() && ib < bfb.size()) {
      const bool sideA = (bfa.size() - ia) <= (bfb.size() - ib);
      vector<int>& Q = sideA ? bfa : bfb;
      Marker& mine = sideA ? mkB1 : mkB2;
      Marker& other = sideA ? mkB2 : mkB1;
      int x = sideA ? bfa[ia++] : bfb[ib++];
      for (int y : G.adj[x]) {
        if (--budget < 0) return false;
        if (y == skipv || s(y, k) < th) continue;
        if (stable && y != a && y != b) {
          auto it = stable->old.find(y);
          if (it != stable->old.end() && it->second < th) continue;
        }
        if (excl) {
          long long key = x < y ? (((long long)x << 32) | (unsigned)y) : (((long long)y << 32) | (unsigned)x);
          if (excl->count(key)) continue;
        }
        if (other.test(y)) return true;
        if (!mine.test_set(y)) Q.push_back(y);
      }
    }
    return false;
  }

  // Forest repair of one level (Algorithm repair).
  void repair_level(int k) {
    Forest& Fk = F[k - 1];
    LevelDirty& D = dirty[k - 1];
    ++nstamp;
    if (nstamp == 0) {  // wrap-around: reset stamps
      for (auto& Fx : F)
        for (auto& x : Fx.nodes) x.dmark = x.bst = x.gst = 0;
      nstamp = 1;
    }
    auto old_sig = [&](int v) {
      auto it = D.old.find(v);
      return it == D.old.end() ? s(v, k) : it->second;
    };
    vector<int> dl;
    auto mark_up = [&](int x) {
      while (x != -1 && Fk.nodes[x].dmark != nstamp) {
        Fk.nodes[x].dmark = nstamp;
        dl.push_back(x);
        x = Fk.nodes[x].parent;
      }
    };
    auto pos = [&](int v) -> int {  // node of v in the old forest, or -1
      if (!(old_sig(v) > NEG_INF) || (int)nodeOf[v].size() < k) return -1;
      return nodeOf[v][k - 1];
    };
    auto mark_vertex = [&](int v) {
      int x = pos(v);
      if (x >= 0) mark_up(x);
    };
    auto full_rebuild = [&]() {
      // members = old members that stay (own lists) + new members
      // (a failed repair may already have created new nodes: deduplicate)
      vector<int> mem;
      mem.reserve(level_size(k));
      mkB1.next();
      for (auto& X : Fk.nodes)
        if (X.alive)
          for (int v : X.own)
            if (s(v, k) > NEG_INF && !mkB1.test_set(v)) mem.push_back(v);
      for (auto& [v, o] : D.old)
        if (!(o > NEG_INF) && s(v, k) > NEG_INF && !mkB1.test_set(v)) mem.push_back(v);
      ms.loose += mem.size();
      Timer trb;
      build_forest(k, std::move(mem));
      t_rebuild += trb.sec();
    };
    const size_t nk_level = level_size(k);
    const double lmax = hybrid_forest ? rebuild_ratio * nk_level : INF;
    if (hybrid_forest && !whole_tree_repair && !comp_rebuild &&
        D.old.size() + D.edges.size() / 2 > lmax) {
      // Every changed value, and every changed edge's common ancestor, adds
      // loose vertices: the repair would exceed the threshold.
      if (dbg2())
        fprintf(stderr, "[rb] k=%d early nk=%zu old=%zu edges=%zu\n", k, nk_level, D.old.size(),
                D.edges.size());
      full_rebuild();
      ++levels_rebuilt;
      return;
    }
    bool anchored = false;  // regions may have a clean parent (anchor)
    if (whole_tree_repair || comp_rebuild) {
      // Baseline: dirty = whole trees that contain any change.
      auto mark_tree = [&](int v) {
        int x = pos(v);
        if (x < 0) return;
        while (Fk.nodes[x].parent != -1) x = Fk.nodes[x].parent;
        if (Fk.nodes[x].dmark == nstamp) return;
        vector<int> st{x};
        while (!st.empty()) {
          int y = st.back();
          st.pop_back();
          Fk.nodes[y].dmark = nstamp;
          dl.push_back(y);
          for (int c : Fk.nodes[y].kids) st.push_back(c);
        }
      };
      for (auto& [v, o] : D.old) {
        mark_tree(v);
        if (s(v, k) > o)
          for (int d : G.adj[v]) mark_tree(d);
      }
      for (auto [a, b] : D.edges) {
        mark_tree(a);
        mark_tree(b);
      }
    } else if (!bounded_marking) {
      // Ancestor-closed marking (seeds D1-D3, whole root paths).
      for (auto& [v, o] : D.old) mark_vertex(v);
      for (auto [a, b] : D.edges) {
        mark_vertex(a);
        mark_vertex(b);
      }
      for (auto& [v, o] : D.old) {
        if (!(s(v, k) > o)) continue;
        for (int d : G.adj[v])
          if (s(d, k) > o) mark_vertex(d);
      }
    } else {
      // Level-bounded marking (Definition dirty). Every seed comes with an
      // interval [b, t]: levels outside it are unaffected by the seed, so
      // only the ancestors of its old node with level in [b, t] are marked.
      // (S1) sigma change: [min(old,new), max(old,new)];
      // (S2) neighbour d of a raised vertex z: [old(z), new(z)];
      // (S3) endpoint of a changed edge: [level(LCA), top] in one tree,
      //      [-inf, +inf] otherwise.
      // Connectivity certificates. (i) A deleted edge whose endpoints stay
      // connected at level min(new values) cannot split any component, so it
      // needs no seed. (ii) A vertex whose value decreases (possibly leaving
      // the level) and that has no decreasing neighbour is relocated in place
      // (removed from its node, appended to the node of its new level) if its
      // remaining neighbours stay connected without it; then it needs no
      // seed. Everything else falls back to the seeds below.
      std::unordered_set<int> direct;
      std::unordered_set<long long> certified, merged;
      auto ekey = [](int a, int b) {
        if (a > b) std::swap(a, b);
        return ((long long)a << 32) | (unsigned)b;
      };
      Timer tcert;
      if (certificates) {
        size_t na = std::max<size_t>(1, level_size(1));
        long long budget = (long long)(0.1 * nk_level * (2.0 * G.m / na + 1)) + 50000;
        std::unordered_map<int, vector<int>> delp;
        for (auto [a, b] : D.edges)
          if (!G.has(a, b)) {
            delp[a].push_back(b);
            delp[b].push_back(a);
          }
        auto lowered = [&](int y) {
          auto it = D.old.find(y);
          return it != D.old.end() && s(y, k) < it->second;
        };
        std::unordered_set<long long> ins;  // inserted edges of this level
        for (auto [a, b] : D.edges)
          if (G.has(a, b)) ins.insert(ekey(a, b));
        // Inserted edges between old members whose values do not change are
        // applied exactly by path merging; they need no seed.
        for (auto [a, b] : D.edges) {
          if (!G.has(a, b) || D.old.count(a) || D.old.count(b)) continue;
          int pa = pos(a), pb = pos(b);
          if (pa < 0 || pb < 0) continue;
          path_merge(Fk, k, pa, pb, std::min(s(a, k), s(b, k)));
          merged.insert(ekey(a, b));
          ++cert_merges;
        }
        std::unordered_map<int, int> leave;
        vector<std::tuple<int, int, int>> moves;  // (v, old node, landing node or -1)
        vector<int> nb;
        for (auto& [v, o] : D.old) {
          double n = s(v, k);
          if (!(o > NEG_INF) || budget <= 0) continue;
          if (n > o) {
            // Raised vertex: relocated in place if it has no changed
            // neighbour, its neighbours above o stay connected without it and
            // without the inserted edges (so it merges nothing), and the
            // forest has a node at its new level containing those neighbours.
            int x = pos(v);
            if (x < 0) continue;
            bool ok = true;
            nb.clear();
            for (int y : G.adj[v]) {
              if (D.old.count(y)) {
                ok = false;
                break;
              }
              if (s(y, k) > o) nb.push_back(y);
            }
            if (!ok || nb.empty()) continue;
            int y1 = nb[0];
            for (int y : nb)
              if (s(y, k) > s(y1, k)) y1 = y;
            if (s(y1, k) < n) continue;
            int land = pos(y1);
            while (land != -1 && Fk.nodes[land].level > n) land = Fk.nodes[land].parent;
            if (land == -1 || Fk.nodes[land].level != n) continue;
            {  // the new node must lie in the subtree of the old one
              int z = land;
              while (z != -1 && z != x && Fk.nodes[z].level > o) z = Fk.nodes[z].parent;
              if (z != x) continue;
            }
            for (int y : nb) {
              if (y == y1) continue;
              if (!cert_connected(k, y1, y, std::min(n, s(y, k)), budget, v, &ins, &D)) {
                ok = false;
                break;
              }
            }
            if (!ok) {
              ++cert_fail;
              continue;
            }
            moves.emplace_back(v, x, land);
            leave[x]++;
            if (dbg3())
              fprintf(stderr, "[cert] k=%d raise v=%d o=%g n=%g from=%d land=%d nb=%zu\n", k, v, o, n,
                      x, land, nb.size());
            continue;
          }
          if (!(n < o)) continue;
          int x = pos(v);
          if (x < 0) continue;
          bool ok = true;
          nb.clear();
          auto consider = [&](int y) {
            if (lowered(y)) ok = false;
            else if (s(y, k) > n) nb.push_back(y);
          };
          for (int y : G.adj[v]) consider(y);
          auto it = delp.find(v);
          if (it != delp.end())
            for (int y : it->second) consider(y);
          if (!ok) continue;
          int land = -1;
          if (n > NEG_INF) {
            int z = x;
            while (z != -1 && Fk.nodes[z].level > n) z = Fk.nodes[z].parent;
            if (z == -1 || Fk.nodes[z].level != n) continue;  // no node at the new level
            land = z;
          }
          if (nb.size() >= 2) {
            int y1 = nb[0];
            for (int y : nb)
              if (s(y, k) > s(y1, k)) y1 = y;
            for (int y : nb) {
              if (y == y1) continue;
              if (!cert_connected(k, y1, y, std::min(o, s(y, k)), budget, v, &ins, &D)) {
                ok = false;
                break;
              }
            }
          }
          if (!ok) {
            ++cert_fail;
            continue;
          }
          moves.emplace_back(v, x, land);
          leave[x]++;
          if (dbg3())
            fprintf(stderr, "[cert] k=%d move v=%d o=%g n=%g from=%d land=%d nb=%zu\n", k, v, o, n, x,
                    land, nb.size());
        }
        for (auto [v, x, land] : moves) {
          if (leave[x] >= (int)Fk.nodes[x].own.size()) continue;  // node would become empty
          direct.insert(v);
          auto& ow = Fk.nodes[x].own;
          ow.erase(std::find(ow.begin(), ow.end(), v));
          if (land >= 0) {
            Fk.nodes[land].own.push_back(v);
            nodeOf[v][k - 1] = land;
          }
          ++cert_moves;
        }
        // a direct vertex that left the level covers its edges; a direct
        // vertex that only moved down still needs its deleted edges certified
        auto gone = [&](int v) { return direct.count(v) && !(s(v, k) > NEG_INF); };
        for (auto [a, b] : D.edges) {
          if (budget <= 0) break;
          if (gone(a) || gone(b)) continue;
          if (!merged.empty() && merged.count(ekey(a, b))) continue;
          if (!(old_sig(a) > NEG_INF) || !(old_sig(b) > NEG_INF)) continue;
          // thresholds at which both endpoints are present before and after
          double th = std::min(std::min(s(a, k), old_sig(a)), std::min(s(b, k), old_sig(b)));
          if (!(th > NEG_INF)) continue;
          // deleted edge: endpoints still connected (no split); inserted edge:
          // endpoints already connected without it (no merge). Both through
          // structure that exists before and after the batch.
          if (cert_connected(k, a, b, th, budget, -1, &ins, &D)) {
            certified.insert(ekey(a, b));
            ++cert_edges;
            if (dbg3())
              fprintf(stderr, "[cert] k=%d edge %d-%d th=%g\n", k, a, b, th);
          } else {
            ++cert_fail;
          }
        }
      }
      if (dbg3()) {
        fprintf(stderr, "[rep] k=%d old:", k);
        for (auto& [v, o] : D.old) fprintf(stderr, " %d:%g>%g%s", v, o, s(v, k), direct.count(v) ? "D" : "");
        fprintf(stderr, " edges:");
        for (auto [a, b] : D.edges) fprintf(stderr, " %d-%d%s%s", a, b, G.has(a, b) ? "+" : "-", certified.count(ekey(a, b)) ? "C" : "");
        fprintf(stderr, "\n");
      }
      t_cert += tcert.sec();
      struct Seg {
        double b, t;
        int x;
        bool operator<(const Seg& o) const { return b < o.b; }
      };
      vector<Seg> segs;
      for (auto& [v, o] : D.old) {
        if (direct.count(v)) continue;
        double n = s(v, k);
        if (o > NEG_INF) {
          int x = pos(v);
          if (x >= 0)
            segs.push_back({n > NEG_INF ? std::min(o, n) : NEG_INF, std::max(o, n), x});
        }
        if (n > o)
          for (int d : G.adj[v])
            if (s(d, k) > o) {
              int x = pos(d);
              if (x >= 0) segs.push_back({o, n, x});
            }
      }
      for (auto [a, b] : D.edges) {
        // edges of a direct vertex that left the level are covered by its certificate
        if ((direct.count(a) && !(s(a, k) > NEG_INF)) || (direct.count(b) && !(s(b, k) > NEG_INF)))
          continue;
        if (!certified.empty() && certified.count(ekey(a, b))) continue;
        if (!merged.empty() && merged.count(ekey(a, b))) continue;
        int pa = pos(a), pb = pos(b);
        if (pa < 0 || pb < 0) {
          if (pa >= 0) segs.push_back({NEG_INF, INF, pa});
          if (pb >= 0) segs.push_back({NEG_INF, INF, pb});
          continue;
        }
        int x = pa, y = pb;  // LCA by levels (levels decrease upwards)
        int steps = 0;
        while (x != y && x != -1 && y != -1 && steps < 4096) {
          double lx = Fk.nodes[x].level, ly = Fk.nodes[y].level;
          if (lx >= ly) x = Fk.nodes[x].parent;
          if (ly >= lx) y = Fk.nodes[y].parent;
          ++steps;
        }
        // (a capped walk falls back to the conservative interval)
        bool same = (x == y && x != -1);
        double bnd = same ? Fk.nodes[x].level : NEG_INF;
        double top = same ? std::max(std::min(old_sig(a), old_sig(b)),
                                     std::min(s(a, k), s(b, k)))
                          : INF;
        segs.push_back({bnd, top, pa});
        segs.push_back({bnd, top, pb});
      }
      std::sort(segs.begin(), segs.end());
      // Increasing bounds: a walk that meets a dirty node can stop, because
      // that node's segment already reaches a level <= the current bound.
      double lsz_mark = 0;
      for (auto [bnd, top, x] : segs) {
        if (lsz_mark > lmax) break;
        int last = -1;
        while (x != -1 && Fk.nodes[x].level > top && Fk.nodes[x].dmark != nstamp) {
          last = x;
          x = Fk.nodes[x].parent;
        }
        if (x == -1) {
          // The whole root path lies above the interval (a new member joins
          // this tree below its root): the root becomes dirty.
          if (bnd == NEG_INF && last != -1) {
            Fk.nodes[last].dmark = nstamp;
            dl.push_back(last);
          }
          continue;
        }
        while (x != -1 && Fk.nodes[x].dmark != nstamp && Fk.nodes[x].level >= bnd) {
          Fk.nodes[x].dmark = nstamp;
          dl.push_back(x);
          lsz_mark += Fk.nodes[x].own.size();
          x = Fk.nodes[x].parent;
        }
      }
      if (lsz_mark > lmax) {
        if (dbg2())
          fprintf(stderr, "[rb] k=%d mark nk=%zu old=%zu edges=%zu lsz=%.0f nseg=%zu\n", k, nk_level,
                  D.old.size(), D.edges.size(), lsz_mark, segs.size());
        full_rebuild();
        ++levels_rebuilt;
        return;
      }
      // Convexity: fill clean gaps between dirty nodes on a root path, so
      // that dirty regions do not nest. Dirty levels are >= bmin, so a walk
      // stops below bmin; walks that find no dirty ancestor are memoized.
      double bmin = segs.empty() ? 0 : segs.front().b;
      size_t nd = dl.size();
      vector<int> path;
      for (size_t i = 0; i < nd; ++i) {
        int p = Fk.nodes[dl[i]].parent;
        if (p == -1 || Fk.nodes[p].dmark == nstamp) continue;
        path.clear();
        bool hit = false;
        for (int x = p; x != -1;) {
          FNode& X = Fk.nodes[x];
          if (X.dmark == nstamp) {
            hit = true;
            break;
          }
          if (X.gst == nstamp || X.level < bmin) break;
          path.push_back(x);
          x = X.parent;
        }
        for (int y : path) {
          if (hit) {
            Fk.nodes[y].dmark = nstamp;
            dl.push_back(y);
          } else {
            Fk.nodes[y].gst = nstamp;
          }
        }
      }
      anchored = true;
    }
    ms.dirty_nodes += dl.size();
    Timer tuf;
    // Regions: maximal dirty subtrees. A region whose lowest node has a clean
    // parent (its anchor) is repaired on its own and re-attached; regions
    // whose lowest node is a root form the root group (id 0).
    vector<int> zlow, zanc;
    if (anchored) {
      std::sort(dl.begin(), dl.end(),
                [&](int a, int b) { return Fk.nodes[a].level < Fk.nodes[b].level; });
      for (int x : dl) {
        FNode& X = Fk.nodes[x];
        int p = X.parent;
        if (p == -1) {
          X.rid = 0;
        } else if (Fk.nodes[p].dmark == nstamp) {
          X.rid = Fk.nodes[p].rid;
        } else {
          X.rid = (int)zlow.size() + 1;
          zlow.push_back(x);
          zanc.push_back(p);
        }
      }
    } else {
      for (int x : dl) Fk.nodes[x].rid = 0;
    }
    if (hybrid_forest) {
      size_t lsz = 0;
      for (int x : dl) lsz += Fk.nodes[x].own.size();
      if (lsz > lmax) {
        // Rebuilding the level from scratch is cheaper than the local repair.
        full_rebuild();
        ++levels_rebuilt;
        return;
      }
    }
    // loose vertices and clean blocks
    mkL.next();
    vector<int> L, blocks;
    for (int x : dl)
      for (int o : Fk.nodes[x].own)
        if (s(o, k) > NEG_INF && !mkL.test_set(o)) {
          L.push_back(o);
          lreg[o] = Fk.nodes[x].rid;
        }
    for (auto& [v, o] : D.old)
      if (o == NEG_INF && s(v, k) > NEG_INF && !mkL.test_set(v)) {
        L.push_back(v);
        lreg[v] = 0;
      }
    for (int x : dl)
      for (int c : Fk.nodes[x].kids)
        if (Fk.nodes[c].dmark != nstamp) {
          blocks.push_back(c);
          Fk.nodes[c].rid = Fk.nodes[x].rid;
        }
    ms.loose += L.size();
    uf.next();
    mkAct.next();
    for (int b : blocks) {
      Fk.nodes[b].bst = nstamp;
      Fk.nodes[b].broot = b;
      uf.make(Fk.nodes[b].own[0], b);
    }
    std::sort(L.begin(), L.end(), [&](int a, int b) {
      double sa = s(a, k), sb = s(b, k);
      return sa > sb || (sa == sb && a < b);
    });
    // Union-find over loose vertices and blocks. A union across regions, or a
    // clean neighbour outside the region, falsifies a bound: the level is then
    // rebuilt from scratch.
    bool fail = false;
    size_t i = 0;
    while (i < L.size() && !fail) {
      double th = s(L[i], k);
      size_t j = i;
      while (j < L.size() && s(L[j], k) == th) ++j;
      for (size_t t = i; t < j; ++t) {
        uf.make(L[t]);
        mkAct.set(L[t]);
      }
      for (size_t t = i; t < j && !fail; ++t) {
        int v = L[t];
        int rv = lreg[v];
        for (int y : G.adj[v]) {
          if (mkAct.test(y)) {
            if (lreg[y] != rv) {
              fail = true;
              break;
            }
            uf.unite(v, y);
          } else if (!mkL.test(y)) {
            double sy = s(y, k);
            if (sy == NEG_INF) continue;
            if (sy >= th) {
              int B = block_of(Fk, y, k);
              if (B < 0 || Fk.nodes[B].rid != rv) {
                if (rv == 0) {
                  ++bad_adjacency;  // impossible in the root group
                  if (dbg1())
                    fprintf(stderr, "[dbg] k=%d loose v=%d s=%g (old=%g) clean y=%d s=%g B=%d\n",
                            k, v, s(v, k), old_sig(v), y, sy, B);
                }
                fail = true;
                break;
              }
              uf.unite(v, Fk.nodes[B].own[0]);
            } else if (rv == 0) {
              ++bad_adjacency;  // proven impossible in the root group
              if (dbg1())
                fprintf(stderr, "[dbg] k=%d loose v=%d s=%g clean y=%d lower s=%g\n", k, v,
                        s(v, k), y, sy);
            }
          }
        }
      }
      if (fail) break;
      make_level_nodes(Fk, k, th, L, i, j);
      i = j;
    }
    // Every anchored region must form a single component: it then replaces
    // its old lowest node below the unchanged anchor.
    vector<int> rroot(zlow.size() + 1, -1);
    if (!fail && !zlow.empty()) {
      auto chk = [&](int unit, int r) {
        int f = uf.find(unit);
        if (rroot[r] == -1) rroot[r] = f;
        else if (rroot[r] != f) fail = true;
      };
      for (int v : L)
        if (lreg[v] > 0) chk(v, lreg[v]);
      for (int b : blocks)
        if (Fk.nodes[b].rid > 0) chk(Fk.nodes[b].own[0], Fk.nodes[b].rid);
      for (size_t r = 1; r <= zlow.size() && !fail; ++r)
        if (rroot[r] == -1 || uf.top[rroot[r]] < 0) fail = true;
    }
    if (fail) {
      ++levels_fallback;
      full_rebuild();
      return;
    }
    ++levels_repaired;
    t_uf += tuf.sec();
    for (size_t r = 1; r <= zlow.size(); ++r) {
      int T = uf.top[rroot[r]], Pn = zanc[r - 1], Z = zlow[r - 1];
      for (int& c : Fk.nodes[Pn].kids)
        if (c == Z) {
          c = T;
          break;
        }
      Fk.nodes[T].parent = Pn;
    }
    // Blocks not adopted by a new node become roots.
    for (int b : blocks) {
      int p = Fk.nodes[b].parent;
      if (p != -1 && Fk.nodes[p].dmark == nstamp) Fk.nodes[b].parent = -1;
    }
    for (int x : dl) Fk.release(x);
  }
};

// Canonical comparison of two merge-forest hierarchies level by level:
// each alive node is represented as (sorted own-member set, canonical id of parent, level),
// where canonical ids order alive nodes lexicographically by their sorted own-member sets.
// Returns the number of differing levels (0 iff all levels and invariants match).
inline int compare_canonical_forests(const SigIndex& a, const SigIndex& b) {
  if (a.levels() != b.levels()) return std::max(1, std::abs(a.levels() - b.levels()));
  struct CanonNode {
    vector<int> mem;
    int parent_cid = -1;
    double level = 0;
    bool operator==(const CanonNode& o) const {
      return parent_cid == o.parent_cid && level == o.level && mem == o.mem;
    }
  };
  auto canonicalize = [](const Forest& Fk, const vector<vector<int>>& nodeOf, int k,
                         vector<CanonNode>& out) -> bool {
    out.clear();
    vector<int> alive_ids;
    alive_ids.reserve(Fk.nalive);
    for (int i = 0; i < (int)Fk.nodes.size(); ++i)
      if (Fk.nodes[i].alive) alive_ids.push_back(i);
    if ((int)alive_ids.size() != Fk.nalive) return false;
    vector<vector<int>> mems(Fk.nodes.size());
    for (int id : alive_ids) {
      if (Fk.nodes[id].own.empty()) return false;
      mems[id] = Fk.nodes[id].own;
      std::sort(mems[id].begin(), mems[id].end());
      for (int v : mems[id]) {
        if (v < 0 || v >= (int)nodeOf.size() || (int)nodeOf[v].size() < k ||
            nodeOf[v][k - 1] != id)
          return false;
      }
    }
    std::sort(alive_ids.begin(), alive_ids.end(),
              [&](int x, int y) { return mems[x] < mems[y]; });
    vector<int> cid(Fk.nodes.size(), -2);
    for (size_t r = 0; r < alive_ids.size(); ++r) cid[alive_ids[r]] = (int)r;
    // Check parent <-> kids consistency
    vector<vector<int>> exp_kids(alive_ids.size()), got_kids(alive_ids.size());
    for (size_t r = 0; r < alive_ids.size(); ++r) {
      int id = alive_ids[r];
      int p = Fk.nodes[id].parent;
      if (p != -1) {
        if (p < 0 || p >= (int)cid.size() || cid[p] < 0) return false;
        exp_kids[cid[p]].push_back((int)r);
      }
      for (int c : Fk.nodes[id].kids) {
        if (c < 0 || c >= (int)cid.size() || cid[c] < 0) return false;
        got_kids[r].push_back(cid[c]);
      }
    }
    for (size_t r = 0; r < alive_ids.size(); ++r) {
      std::sort(exp_kids[r].begin(), exp_kids[r].end());
      std::sort(got_kids[r].begin(), got_kids[r].end());
      if (exp_kids[r] != got_kids[r]) return false;
    }
    out.resize(alive_ids.size());
    for (size_t r = 0; r < alive_ids.size(); ++r) {
      int id = alive_ids[r];
      int p = Fk.nodes[id].parent;
      out[r].mem = std::move(mems[id]);
      out[r].parent_cid = (p == -1) ? -1 : cid[p];
      out[r].level = Fk.nodes[id].level;
    }
    return true;
  };
  int bad = 0;
  vector<CanonNode> ca, cb;
  for (int k = 1; k <= a.levels(); ++k) {
    bool oka = canonicalize(a.F[k - 1], a.nodeOf, k, ca);
    bool okb = canonicalize(b.F[k - 1], b.nodeOf, k, cb);
    if (!oka || !okb || ca != cb) ++bad;
  }
  return bad;
}

}  // namespace sach
