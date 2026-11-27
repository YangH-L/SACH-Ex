// Online HSC search: Basic (global projection), HSCQ (local expansion with
// early termination) and HSCAQ (HSCQ plus cross-query reuse).
#pragma once
#include "sigma.h"

namespace sach {

// HSC of q inside a materialized graph, given sigma_k for its k-core:
// the component of q among vertices with sigma >= sigma(q).
inline void answer_from_sigma(const PGraph& G, int q,
                              const std::function<double(int)>& sk,
                              Marker& mk, vector<int>& out) {
  out.clear();
  double th = sk(q);
  if (th == NEG_INF) return;
  mk.next();
  mk.set(q);
  out.push_back(q);
  for (size_t i = 0; i < out.size(); ++i)
    for (int y : G.adj[out[i]])
      if (!mk.test(y) && sk(y) >= th) {
        mk.set(y);
        out.push_back(y);
      }
}

// Basic: materialize the whole projected graph, decompose, peel, answer.
inline void hsc_basic(const HIN& g, const MetaPath& P, int q, int k,
                      vector<int>& out) {
  out.clear();
  if (g.type[q] != P.anchor()) return;
  vector<int> anchors = g.vertices_of_type(P.anchor());
  Projection pr;
  pr.init(&g, P);
  pr.build_all(anchors);
  PGraph G;
  materialize(pr, anchors, G);
  vector<int> core;
  core_decomp(G, anchors, core);
  if (core[q] < k) return;
  vector<int> mem;
  for (int v : anchors)
    if (core[v] >= k) mem.push_back(v);
  std::sort(mem.begin(), mem.end(), [&](int a, int b) {
    return g.w[a] < g.w[b] || (g.w[a] == g.w[b] && a < b);
  });
  vector<double> sv(g.n, NEG_INF);
  SigmaPeeler pe;
  pe.run(G, g.w, core, mem, k, sv);
  Marker mk;
  mk.ensure(g.n);
  answer_from_sigma(G, q, [&](int v) { return sv[v]; }, mk, out);
}

// One P-connected component of the projected graph in local CSR form.
struct CompCSR {
  vector<int> verts;        // local id -> global id
  vector<int> off, adj;     // CSR over local ids
  vector<int> core;         // core numbers (HSCAQ only)
  vector<int> order;        // local ids sorted by (w, global id) (HSCAQ only)
  size_t bytes() const {
    return 4 * (verts.size() + off.size() + adj.size() + core.size() + order.size());
  }
};

// Local search engine shared by HSCQ and HSCAQ.
struct LocalSearch {
  const HIN* g = nullptr;
  MetaPath P;
  bool persistent = false;  // HSCAQ: keep component caches across queries
  Projection pr;            // forward/backward expansions only
  vector<int> compOf, lid;  // global -> cached component / local id
  vector<CompCSR> comps;
  Marker seenA, seenM, mk;
  vector<int> rbuf, abuf;
  // scratch over local ids
  vector<int> deg, st;
  vector<double> kill;
  vector<char> alive, inK;
  double t_expand = 0, t_core = 0, t_peel = 0;

  void init(const HIN* gg, const MetaPath& p, bool persist) {
    g = gg;
    P = p;
    persistent = persist;
    pr.init(g, P);
    int n = g->n;
    compOf.assign(n, -1);
    lid.assign(n, -1);
    comps.clear();
    seenA.ensure(n);
    seenM.ensure(n);
    mk.ensure(n);
  }

  // Explores the factorized graph from q and returns the component in CSR.
  void explore(int q, CompCSR& C) {
    C = CompCSR();
    seenA.next();
    seenM.next();
    vector<int> roff{0}, rpool;                      // R(u) per local anchor
    std::unordered_map<int, pair<int, int>> aspan;   // middle -> span in apool
    vector<int> apool;
    seenA.set(q);
    C.verts.push_back(q);
    for (size_t i = 0; i < C.verts.size(); ++i) {
      int u = C.verts[i];
      lid[u] = (int)i;
      pr.forward(u, rbuf);
      rpool.insert(rpool.end(), rbuf.begin(), rbuf.end());
      roff.push_back((int)rpool.size());
      for (int x : rbuf) {
        if (seenM.test_set(x)) continue;
        pr.backward(x, P.h(), abuf);
        aspan[x] = {(int)apool.size(), (int)abuf.size()};
        apool.insert(apool.end(), abuf.begin(), abuf.end());
        for (int v : abuf)
          if (!seenA.test_set(v)) C.verts.push_back(v);
      }
    }
    int nc = (int)C.verts.size();
    for (int i = 0; i < nc; ++i) lid[C.verts[i]] = i;
    C.off.assign(nc + 1, 0);
    vector<int> nb;
    for (int i = 0; i < nc; ++i) {
      mk.next();
      mk.set(C.verts[i]);
      nb.clear();
      for (int t = roff[i]; t < roff[i + 1]; ++t) {
        auto [b, len] = aspan[rpool[t]];
        for (int j = b; j < b + len; ++j) {
          int v = apool[j];
          if (!mk.test_set(v)) nb.push_back(lid[v]);
        }
      }
      C.adj.insert(C.adj.end(), nb.begin(), nb.end());
      C.off[i + 1] = (int)C.adj.size();
    }
  }

  void ensure_local(int nc) {
    if ((int)deg.size() < nc) {
      deg.resize(nc);
      kill.resize(nc);
      alive.resize(nc);
      inK.resize(nc);
    }
  }

  // Peels members (local ids, sorted by (w,id), deg[] = degree inside the
  // k-core) until q is removed; returns the HSC of q (global ids).
  void peel_answer(const CompCSR& C, int ql, int k, const vector<int>& mem,
                   vector<int>& out) {
    out.clear();
    for (int v : mem) {
      alive[v] = 1;
      kill[v] = NEG_INF;
    }
    const vector<double>& w = g->w;
    double qlevel = NEG_INF;
    size_t i = 0, N = mem.size();
    while (i < N) {
      int v = mem[i];
      if (!alive[v]) {
        ++i;
        continue;
      }
      double th = w[C.verts[v]];
      size_t j = i;
      while (j < N && w[C.verts[mem[j]]] == th) {
        int z = mem[j];
        if (alive[z]) {
          alive[z] = 0;
          kill[z] = th;
          st.push_back(z);
        }
        ++j;
      }
      while (!st.empty()) {
        int z = st.back();
        st.pop_back();
        for (int t = C.off[z]; t < C.off[z + 1]; ++t) {
          int y = C.adj[t];
          if (alive[y] && --deg[y] < k) {
            alive[y] = 0;
            kill[y] = th;
            st.push_back(y);
          }
        }
      }
      i = j;
      if (!alive[ql]) {
        qlevel = kill[ql];
        break;
      }
    }
    // members alive or removed at qlevel have sigma >= qlevel
    for (int v : mem) inK[v] = 1;
    mk.next();
    mk.set(ql);
    vector<int> loc{ql};
    for (size_t t = 0; t < loc.size(); ++t) {
      int z = loc[t];
      for (int e = C.off[z]; e < C.off[z + 1]; ++e) {
        int y = C.adj[e];
        if (!inK[y] || mk.test(y)) continue;
        if (!(alive[y] || kill[y] >= qlevel)) continue;
        mk.set(y);
        loc.push_back(y);
      }
    }
    for (int v : mem) {
      inK[v] = 0;
      alive[v] = 0;
    }
    out.reserve(loc.size());
    for (int v : loc) out.push_back(C.verts[v]);
  }

  // HSCQ: local expansion from q, local k-core, early-terminating peeling.
  void hscq(int q, int k, vector<int>& out) {
    out.clear();
    if (g->type[q] != P.anchor()) return;
    Timer t;
    CompCSR C;
    explore(q, C);
    t_expand += t.sec();
    t.reset();
    int nc = (int)C.verts.size();
    ensure_local(nc);
    for (int i = 0; i < nc; ++i) {
      deg[i] = C.off[i + 1] - C.off[i];
      alive[i] = 1;
    }
    for (int i = 0; i < nc; ++i)
      if (deg[i] < k && alive[i]) {
        alive[i] = 0;
        st.push_back(i);
        while (!st.empty()) {
          int z = st.back();
          st.pop_back();
          for (int e = C.off[z]; e < C.off[z + 1]; ++e) {
            int y = C.adj[e];
            if (alive[y] && --deg[y] < k) {
              alive[y] = 0;
              st.push_back(y);
            }
          }
        }
      }
    int ql = 0;  // q is the first explored vertex
    bool qin = alive[ql];
    vector<int> mem;
    if (qin)
      for (int i = 0; i < nc; ++i)
        if (alive[i]) mem.push_back(i);
    for (int i = 0; i < nc; ++i) alive[i] = 0;
    t_core += t.sec();
    t.reset();
    if (qin) {
      const vector<double>& w = g->w;
      std::sort(mem.begin(), mem.end(), [&](int a, int b) {
        double wa = w[C.verts[a]], wb = w[C.verts[b]];
        return wa < wb || (wa == wb && C.verts[a] < C.verts[b]);
      });
      peel_answer(C, ql, k, mem, out);
    }
    t_peel += t.sec();
  }

  // HSCAQ: caches each explored component (CSR, core numbers, weight order)
  // and reuses it for later queries with any k (solution-space reuse).
  void hscaq(int q, int k, vector<int>& out) {
    out.clear();
    if (g->type[q] != P.anchor()) return;
    Timer t;
    if (compOf[q] < 0) {
      CompCSR C;
      explore(q, C);
      int nc = (int)C.verts.size();
      // core numbers by bucket peeling on the local CSR
      vector<int> d(nc);
      int maxd = 0;
      for (int i = 0; i < nc; ++i) {
        d[i] = C.off[i + 1] - C.off[i];
        maxd = std::max(maxd, d[i]);
      }
      vector<vector<int>> bucket(maxd + 1);
      for (int i = 0; i < nc; ++i) bucket[d[i]].push_back(i);
      vector<char> done(nc, 0);
      C.core.assign(nc, 0);
      for (int b = 0; b <= maxd; ++b)
        for (size_t p = 0; p < bucket[b].size(); ++p) {
          int i = bucket[b][p];
          if (done[i] || d[i] != b) continue;
          done[i] = 1;
          C.core[i] = b;
          for (int e = C.off[i]; e < C.off[i + 1]; ++e) {
            int y = C.adj[e];
            if (!done[y] && d[y] > b) {
              d[y]--;
              bucket[std::max(d[y], b)].push_back(y);
            }
          }
        }
      C.order.resize(nc);
      std::iota(C.order.begin(), C.order.end(), 0);
      const vector<double>& w = g->w;
      std::sort(C.order.begin(), C.order.end(), [&](int a, int b) {
        double wa = w[C.verts[a]], wb = w[C.verts[b]];
        return wa < wb || (wa == wb && C.verts[a] < C.verts[b]);
      });
      int cid = (int)comps.size();
      for (int v : C.verts) compOf[v] = cid;
      comps.push_back(std::move(C));
    }
    t_expand += t.sec();
    t.reset();
    const CompCSR& C = comps[compOf[q]];
    int ql = lid[q];
    if (C.core[ql] < k) {
      t_core += t.sec();
      return;
    }
    ensure_local((int)C.verts.size());
    vector<int> mem;
    for (int v : C.order)
      if (C.core[v] >= k) mem.push_back(v);
    for (int v : mem) {
      int c = 0;
      for (int e = C.off[v]; e < C.off[v + 1]; ++e)
        if (C.core[C.adj[e]] >= k) ++c;
      deg[v] = c;
    }
    t_core += t.sec();
    t.reset();
    peel_answer(C, ql, k, mem, out);
    t_peel += t.sec();
  }
};

}  // namespace sach
