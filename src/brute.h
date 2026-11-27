// Brute-force references used only by tests.
#pragma once
#include "online.h"

namespace sach {

// Vertex set of the k-core of G restricted to vertices with w >= th.
inline vector<char> kcore_threshold(const PGraph& G, const vector<int>& anchors,
                                    const vector<double>& w, int k, double th) {
  int n = (int)G.adj.size();
  vector<char> in(n, 0);
  vector<int> deg(n, 0), st;
  for (int v : anchors)
    if (w[v] >= th) in[v] = 1;
  for (int v : anchors)
    if (in[v]) {
      int c = 0;
      for (int y : G.adj[v])
        if (in[y]) ++c;
      deg[v] = c;
    }
  for (int v : anchors)
    if (in[v] && deg[v] < k) {
      in[v] = 0;
      st.push_back(v);
    }
  while (!st.empty()) {
    int z = st.back();
    st.pop_back();
    for (int y : G.adj[z])
      if (in[y] && --deg[y] < k) {
        in[y] = 0;
        st.push_back(y);
      }
  }
  return in;
}

// sigma_k for all anchors by threshold enumeration.
inline vector<double> brute_sigma(const PGraph& G, const vector<int>& anchors,
                                  const vector<double>& w, int k) {
  vector<double> out(G.adj.size(), NEG_INF);
  vector<double> ths;
  for (int v : anchors) ths.push_back(w[v]);
  std::sort(ths.begin(), ths.end());
  ths.erase(std::unique(ths.begin(), ths.end()), ths.end());
  for (double th : ths) {
    auto in = kcore_threshold(G, anchors, w, k, th);
    for (int v : anchors)
      if (in[v]) out[v] = th;  // increasing th overwrites
  }
  return out;
}

// HSC by definition: largest threshold keeping q in the k-core, then the
// connected component of q.
inline vector<int> brute_hsc(const PGraph& G, const vector<int>& anchors,
                             const vector<double>& w, int q, int k) {
  vector<double> ths;
  for (int v : anchors) ths.push_back(w[v]);
  std::sort(ths.begin(), ths.end());
  ths.erase(std::unique(ths.begin(), ths.end()), ths.end());
  for (int i = (int)ths.size() - 1; i >= 0; --i) {
    auto in = kcore_threshold(G, anchors, w, k, ths[i]);
    if (!in[q]) continue;
    vector<int> out{q};
    vector<char> seen(G.adj.size(), 0);
    seen[q] = 1;
    for (size_t t = 0; t < out.size(); ++t)
      for (int y : G.adj[out[t]])
        if (in[y] && !seen[y]) {
          seen[y] = 1;
          out.push_back(y);
        }
    std::sort(out.begin(), out.end());
    return out;
  }
  return {};
}

// P-neighbours by walking the full meta-path (level sets, walk semantics).
inline vector<int> brute_pnbrs(const HIN& g, const MetaPath& P, int u) {
  vector<int> cur{u};
  for (size_t i = 1; i < P.t.size(); ++i) {
    std::set<int> s;
    for (int x : cur)
      for (int y : g.adj[x])
        if (g.type[y] == P.t[i]) s.insert(y);
    cur.assign(s.begin(), s.end());
  }
  vector<int> out;
  for (int v : cur)
    if (v != u) out.push_back(v);
  return out;
}

}  // namespace sach
