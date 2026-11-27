// k-significance numbers: sigma_k(v) = max{theta : v in k-core(G[w >= theta])}.
#pragma once
#include "core.h"

namespace sach {

// Peels the k-core of G in increasing weight order. `members` must be the
// k-core vertex set. Writes sigma_k into out[v] for all members.
struct SigmaPeeler {
  vector<int> deg;
  vector<char> alive;
  vector<int> stk;
  void ensure(int n) {
    if ((int)deg.size() < n) {
      deg.resize(n, 0);
      alive.resize(n, 0);
    }
  }
  // members_sorted: k-core vertices sorted by (w asc, id asc).
  void run(const PGraph& G, const vector<double>& w, const vector<int>& core,
           const vector<int>& members_sorted, int k, vector<double>& out) {
    ensure((int)G.adj.size());
    for (int v : members_sorted) alive[v] = 1;
    for (int v : members_sorted) {
      int c = 0;
      for (int y : G.adj[v])
        if (core[y] >= k) ++c;
      deg[v] = c;
    }
    size_t i = 0, N = members_sorted.size();
    while (i < N) {
      int v = members_sorted[i];
      if (!alive[v]) {
        ++i;
        continue;
      }
      double th = w[v];
      size_t j = i;
      while (j < N && w[members_sorted[j]] == th) {
        int z = members_sorted[j];
        if (alive[z]) {
          alive[z] = 0;
          out[z] = th;
          stk.push_back(z);
        }
        ++j;
      }
      while (!stk.empty()) {
        int z = stk.back();
        stk.pop_back();
        for (int y : G.adj[z])
          if (alive[y] && --deg[y] < k) {
            alive[y] = 0;
            out[y] = th;
            stk.push_back(y);
          }
      }
      i = j;
    }
  }
};

// Computes sigma_k(v) for k = 1..min(core(v), Kcap) for all anchors.
inline void compute_all_sigma(const PGraph& G, const vector<double>& w,
                              const vector<int>& core,
                              const vector<int>& anchors, int Kcap,
                              vector<vector<double>>& sig) {
  int n = (int)G.adj.size();
  sig.assign(n, {});
  vector<int> order;
  for (int v : anchors)
    if (core[v] >= 1) order.push_back(v);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    return w[a] < w[b] || (w[a] == w[b] && a < b);
  });
  int maxc = 0;
  for (int v : order) maxc = std::max(maxc, core[v]);
  int K = std::min(maxc, Kcap);
  for (int v : order) sig[v].assign(std::min(core[v], Kcap), NEG_INF);
  vector<double> out(n, NEG_INF);
  SigmaPeeler pe;
  for (int k = 1; k <= K; ++k) {
    if (k > 1) {
      vector<int> nxt;
      nxt.reserve(order.size());
      for (int v : order)
        if (core[v] >= k) nxt.push_back(v);
      order.swap(nxt);
    }
    pe.run(G, w, core, order, k, out);
    for (int v : order) sig[v][k - 1] = out[v];
  }
}

}  // namespace sach
