// Dynamic heterogeneous information network, symmetric meta-paths and the
// factorized meta-path projection (anchor -> middle reachability).
#pragma once
#include "common.h"

namespace sach {

struct HIN {
  int n = 0;
  size_t m = 0;
  vector<int> type;
  vector<string> tname;
  std::unordered_map<string, int> tid;
  vector<double> w;            // significance (only meaningful for anchor types)
  vector<vector<int>> adj;     // sorted by (type(nbr), nbr)
  vector<char> alive;

  bool lt(int a, int b) const {
    return type[a] < type[b] || (type[a] == type[b] && a < b);
  }
  int add_type(const string& s) {
    auto it = tid.find(s);
    if (it != tid.end()) return it->second;
    int id = (int)tname.size();
    tname.push_back(s);
    tid[s] = id;
    return id;
  }
  int get_type(const string& s) const {
    auto it = tid.find(s);
    if (it == tid.end()) {
      fprintf(stderr, "unknown vertex type '%s'\n", s.c_str());
      exit(1);
    }
    return it->second;
  }
  int add_vertex(int t, double wt) {
    type.push_back(t);
    w.push_back(wt);
    adj.emplace_back();
    alive.push_back(1);
    return n++;
  }
  // Index range [b, e) of the neighbours of v that have type t.
  pair<int, int> range_t(int v, int t) const {
    const auto& a = adj[v];
    auto lo = std::lower_bound(a.begin(), a.end(), t,
                               [&](int x, int tt) { return type[x] < tt; });
    auto hi = std::upper_bound(lo, a.end(), t,
                               [&](int tt, int x) { return tt < type[x]; });
    return {int(lo - a.begin()), int(hi - a.begin())};
  }
  bool has_edge(int u, int v) const {
    const auto& a = adj[u];
    auto it = std::lower_bound(a.begin(), a.end(), v,
                               [&](int x, int y) { return lt(x, y); });
    return it != a.end() && *it == v;
  }
  void ins_sorted(vector<int>& a, int v) {
    auto it = std::lower_bound(a.begin(), a.end(), v,
                               [&](int x, int y) { return lt(x, y); });
    a.insert(it, v);
  }
  bool era_sorted(vector<int>& a, int v) {
    auto it = std::lower_bound(a.begin(), a.end(), v,
                               [&](int x, int y) { return lt(x, y); });
    if (it == a.end() || *it != v) return false;
    a.erase(it);
    return true;
  }
  bool add_edge(int u, int v) {
    if (u == v || has_edge(u, v)) return false;
    ins_sorted(adj[u], v);
    ins_sorted(adj[v], u);
    ++m;
    return true;
  }
  bool remove_edge(int u, int v) {
    if (!era_sorted(adj[u], v)) return false;
    era_sorted(adj[v], u);
    --m;
    return true;
  }
  // Removes all incident edges and marks the vertex dead; returns removed edges.
  vector<pair<int, int>> remove_vertex(int v) {
    vector<pair<int, int>> out;
    vector<int> nb = adj[v];
    for (int u : nb) {
      remove_edge(v, u);
      out.push_back({v, u});
    }
    alive[v] = 0;
    return out;
  }
  // Bulk-load helper: call finalize() after pushing raw edges.
  void push_raw(int u, int v) {
    adj[u].push_back(v);
    adj[v].push_back(u);
  }
  void finalize() {
    m = 0;
    for (int v = 0; v < n; ++v) {
      auto& a = adj[v];
      std::sort(a.begin(), a.end(), [&](int x, int y) { return lt(x, y); });
      a.erase(std::unique(a.begin(), a.end()), a.end());
      a.erase(std::remove(a.begin(), a.end(), v), a.end());
      a.shrink_to_fit();
      m += a.size();
    }
    m /= 2;
  }
  vector<int> vertices_of_type(int t) const {
    vector<int> out;
    for (int v = 0; v < n; ++v)
      if (alive[v] && type[v] == t) out.push_back(v);
    return out;
  }
  int count_type(int t) const {
    int c = 0;
    for (int v = 0; v < n; ++v)
      if (alive[v] && type[v] == t) ++c;
    return c;
  }

  // Generic format: types.txt (id name), nodes.txt (id type_id),
  // edges.txt (u v), weights.txt (id weight; optional).
  void load(const string& dir) {
    {
      std::ifstream f(dir + "/types.txt");
      if (!f) {
        fprintf(stderr, "cannot open %s/types.txt\n", dir.c_str());
        exit(1);
      }
      int id;
      string name;
      vector<pair<int, string>> ts;
      while (f >> id >> name) ts.push_back({id, name});
      std::sort(ts.begin(), ts.end());
      for (auto& [i, nm] : ts) {
        int got = add_type(nm);
        if (got != i) {
          fprintf(stderr, "type ids must be 0..T-1 in order\n");
          exit(1);
        }
      }
    }
    {
      FastReader r(dir + "/nodes.txt");
      if (!r.ok()) {
        fprintf(stderr, "cannot open nodes.txt\n");
        exit(1);
      }
      long long id, t;
      vector<pair<long long, long long>> nv;
      while (r.next_ll(id) && r.next_ll(t)) nv.push_back({id, t});
      std::sort(nv.begin(), nv.end());
      type.reserve(nv.size());
      w.reserve(nv.size());
      adj.reserve(nv.size());
      alive.reserve(nv.size());
      for (size_t i = 0; i < nv.size(); ++i) {
        if (nv[i].first != (long long)i) {
          fprintf(stderr, "node ids must be contiguous 0..n-1\n");
          exit(1);
        }
        add_vertex((int)nv[i].second, 0.0);
      }
    }
    {
      FastReader r(dir + "/edges.txt");
      if (!r.ok()) {
        fprintf(stderr, "cannot open edges.txt\n");
        exit(1);
      }
      long long u, v;
      while (r.next_ll(u) && r.next_ll(v)) push_raw((int)u, (int)v);
      finalize();
    }
    {
      std::ifstream f(dir + "/weights.txt");
      if (f) {
        long long id;
        double x;
        while (f >> id >> x) w[id] = x;
      }
    }
  }
};

// Symmetric meta-path t0 - t1 - ... - th - ... - t1 - t0 (an odd number of
// types). Edge types are identified by their endpoint types.
struct MetaPath {
  vector<int> t;
  string name;
  int h() const { return (int)t.size() / 2; }
  int anchor() const { return t[0]; }
  int mid() const { return t[h()]; }
};

inline MetaPath parse_metapath(const HIN& g, const string& s) {
  MetaPath P;
  P.name = s;
  std::stringstream ss(s);
  string tok;
  while (std::getline(ss, tok, '-')) P.t.push_back(g.get_type(tok));
  int L = (int)P.t.size();
  if (L < 3 || L % 2 == 0) {
    fprintf(stderr, "meta-path %s must have an odd number (>=3) of types\n",
            s.c_str());
    exit(1);
  }
  for (int i = 0; i < L; ++i)
    if (P.t[i] != P.t[L - 1 - i]) {
      fprintf(stderr, "meta-path %s is not symmetric\n", s.c_str());
      exit(1);
    }
  return P;
}

// Factorized projection B_P: for every anchor u, R[u] = the middle-type
// vertices reachable from u along the half path t0..th (walk semantics);
// Anc[x] = anchors that reach middle vertex x. Two anchors are P-neighbours
// iff their R-sets intersect.
struct Projection {
  const HIN* g = nullptr;
  MetaPath P;
  vector<vector<int>> R, Anc;
  mutable Marker mk;
  mutable vector<int> cur, nxt;

  void init(const HIN* gg, const MetaPath& p) {
    g = gg;
    P = p;
    R.assign(g->n, {});
    Anc.assign(g->n, {});
    mk.ensure(g->n);
  }
  void resize(int n) {
    if ((int)R.size() < n) {
      R.resize(n);
      Anc.resize(n);
    }
    mk.ensure(n);
  }
  // Middle vertices reachable from anchor u (sorted).
  void forward(int u, vector<int>& out) const {
    cur.clear();
    cur.push_back(u);
    for (int i = 1; i <= P.h() && !cur.empty(); ++i) {
      mk.next();
      nxt.clear();
      for (int x : cur) {
        auto [b, e] = g->range_t(x, P.t[i]);
        const auto& a = g->adj[x];
        for (int j = b; j < e; ++j)
          if (!mk.test_set(a[j])) nxt.push_back(a[j]);
      }
      cur.swap(nxt);
    }
    out.assign(cur.begin(), cur.end());
    std::sort(out.begin(), out.end());
  }
  // Anchors that reach vertex x when x sits at position pos of the half path.
  void backward(int x, int pos, vector<int>& out) const {
    cur.clear();
    cur.push_back(x);
    for (int i = pos - 1; i >= 0 && !cur.empty(); --i) {
      mk.next();
      nxt.clear();
      for (int y : cur) {
        auto [b, e] = g->range_t(y, P.t[i]);
        const auto& a = g->adj[y];
        for (int j = b; j < e; ++j)
          if (!mk.test_set(a[j])) nxt.push_back(a[j]);
      }
      cur.swap(nxt);
    }
    out.assign(cur.begin(), cur.end());
    std::sort(out.begin(), out.end());
  }
  void build_all(const vector<int>& anchors) {
    for (int u : anchors) forward(u, R[u]);
    for (int u : anchors)  // anchors ascending -> Anc lists sorted
      for (int x : R[u]) Anc[x].push_back(u);
  }
  // P-neighbours of u from the stored factorization (sorted).
  void nbrs(int u, vector<int>& out) const {
    mk.next();
    mk.set(u);
    out.clear();
    for (int x : R[u])
      for (int v : Anc[x])
        if (!mk.test_set(v)) out.push_back(v);
    std::sort(out.begin(), out.end());
  }
  size_t entries() const {
    size_t s = 0;
    for (auto& r : R) s += r.size();
    return s;
  }
  // Sum over middle vertices of |Anc(x)|^2: work of a naive materialization.
  double pair_work() const {
    double s = 0;
    for (auto& a : Anc) s += double(a.size()) * double(a.size());
    return s;
  }
};

// Materialized projected graph over anchor vertices (global vertex ids).
struct PGraph {
  vector<vector<int>> adj;
  size_t m = 0;
  void init(int n) {
    adj.assign(n, {});
    m = 0;
  }
  void resize(int n) {
    if ((int)adj.size() < n) adj.resize(n);
  }
  bool has(int u, int v) const { return sv_has(adj[u], v); }
  bool add(int u, int v) {
    if (u == v) return false;
    if (!sv_insert(adj[u], v)) return false;
    sv_insert(adj[v], u);
    ++m;
    return true;
  }
  bool remove(int u, int v) {
    if (!sv_erase(adj[u], v)) return false;
    sv_erase(adj[v], u);
    --m;
    return true;
  }
};

inline void materialize(const Projection& pr, const vector<int>& anchors,
                        PGraph& G) {
  G.init(pr.g->n);
  size_t s = 0;
  for (int u : anchors) {
    pr.nbrs(u, G.adj[u]);
    s += G.adj[u].size();
  }
  G.m = s / 2;
}

}  // namespace sach
