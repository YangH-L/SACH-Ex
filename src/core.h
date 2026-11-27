// k-core decomposition and single-edge core maintenance on a projected graph.
#pragma once
#include "hin.h"

namespace sach {

// Batagelj-Zaversnik bucket algorithm restricted to the given vertex list.
inline void core_decomp(const PGraph& G, const vector<int>& verts,
                        vector<int>& core) {
  int n = (int)G.adj.size();
  core.assign(n, 0);
  if (verts.empty()) return;
  int maxd = 0;
  vector<int> deg(n, 0);
  for (int v : verts) {
    deg[v] = (int)G.adj[v].size();
    maxd = std::max(maxd, deg[v]);
  }
  vector<int> bin(maxd + 2, 0), pos(n, 0), vert(verts.size());
  for (int v : verts) bin[deg[v]]++;
  int start = 0;
  for (int d = 0; d <= maxd; ++d) {
    int c = bin[d];
    bin[d] = start;
    start += c;
  }
  for (int v : verts) {
    pos[v] = bin[deg[v]];
    vert[pos[v]] = v;
    bin[deg[v]]++;
  }
  for (int d = maxd; d >= 1; --d) bin[d] = bin[d - 1];
  bin[0] = 0;
  for (size_t i = 0; i < vert.size(); ++i) {
    int v = vert[i];
    for (int u : G.adj[v]) {
      if (deg[u] > deg[v]) {
        int du = deg[u], pu = pos[u], pw = bin[du], w = vert[pw];
        if (u != w) {
          pos[u] = pw;
          vert[pu] = w;
          pos[w] = pu;
          vert[pw] = u;
        }
        bin[du]++;
        deg[u]--;
      }
    }
  }
  for (int v : verts) core[v] = deg[v];
}

// Core maintenance (subcore traversal). The edge must already be present in
// G for insertion / absent for deletion. Returns vertices whose core changed.
struct CoreMaint {
  Marker inC, evicted;
  vector<int> cd;
  void ensure(int n) {
    inC.ensure(n);
    evicted.ensure(n);
    if ((int)cd.size() < n) cd.resize(n);
  }

  vector<int> insert(const PGraph& G, vector<int>& core, int u, int v) {
    ensure((int)G.adj.size());
    int r = std::min(core[u], core[v]);
    vector<int> cand, q;
    inC.next();
    evicted.next();
    for (int e : {u, v})
      if (core[e] == r && !inC.test_set(e)) cand.push_back(e);
    for (size_t i = 0; i < cand.size(); ++i) {
      int z = cand[i];
      for (int y : G.adj[z])
        if (core[y] == r && !inC.test_set(y)) cand.push_back(y);
    }
    for (int z : cand) {
      int c = 0;
      for (int y : G.adj[z])
        if (core[y] >= r) ++c;
      cd[z] = c;
      if (c <= r) q.push_back(z);
    }
    while (!q.empty()) {
      int z = q.back();
      q.pop_back();
      if (evicted.test_set(z)) continue;
      for (int y : G.adj[z])
        if (inC.test(y) && !evicted.test(y)) {
          if (--cd[y] <= r) q.push_back(y);
        }
    }
    vector<int> up;
    for (int z : cand)
      if (!evicted.test(z)) {
        core[z] = r + 1;
        up.push_back(z);
      }
    return up;
  }

  vector<int> remove(const PGraph& G, vector<int>& core, int u, int v) {
    ensure((int)G.adj.size());
    int r = std::min(core[u], core[v]);
    vector<int> down;
    if (r == 0) return down;
    // inC marks vertices whose mcd has been computed; cd holds mcd.
    inC.next();
    vector<int> q;
    for (int e : {u, v})
      if (core[e] == r) q.push_back(e);
    auto get_mcd = [&](int z) {
      if (!inC.test(z)) {
        int c = 0;
        for (int y : G.adj[z])
          if (core[y] >= r) ++c;
        cd[z] = c;
        inC.set(z);
      }
      return cd[z];
    };
    while (!q.empty()) {
      int z = q.back();
      q.pop_back();
      if (core[z] != r) continue;
      if (get_mcd(z) < r) {
        core[z] = r - 1;
        down.push_back(z);
        for (int y : G.adj[z])
          if (core[y] == r) {
            if (inC.test(y)) cd[y]--;
            q.push_back(y);
          }
      }
    }
    return down;
  }
};

}  // namespace sach
