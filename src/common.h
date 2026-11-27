// SACH re-implementation (C++17): common utilities.
#pragma once
#include <algorithm>
#include <cassert>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace sach {

using std::pair;
using std::string;
using std::vector;

constexpr double NEG_INF = -std::numeric_limits<double>::infinity();
constexpr double INF = std::numeric_limits<double>::infinity();

struct Timer {
  std::chrono::steady_clock::time_point t0;
  Timer() { reset(); }
  void reset() { t0 = std::chrono::steady_clock::now(); }
  double sec() const {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  }
  double ms() const { return sec() * 1000.0; }
};

// Timestamped visited set over [0, n).
struct Marker {
  vector<uint32_t> st;
  uint32_t cur = 1;
  void ensure(size_t n) {
    if (st.size() < n) st.resize(n, 0);
  }
  void next() {
    if (++cur == 0) {
      std::fill(st.begin(), st.end(), 0);
      cur = 1;
    }
  }
  bool test(int i) const { return st[i] == cur; }
  void set(int i) { st[i] = cur; }
  void unset(int i) { st[i] = 0; }
  bool test_set(int i) {
    if (st[i] == cur) return true;
    st[i] = cur;
    return false;
  }
};

inline size_t read_status_kb(const char* key) {
  std::ifstream f("/proc/self/status");
  string line;
  size_t klen = strlen(key);
  while (std::getline(f, line)) {
    if (line.compare(0, klen, key) == 0) {
      return std::stoull(line.substr(klen + 1));
    }
  }
  return 0;
}
inline size_t rss_kb() { return read_status_kb("VmRSS"); }
inline size_t peak_kb() { return read_status_kb("VmHWM"); }

// Sorted-vector set helpers.
inline bool sv_insert(vector<int>& v, int x) {
  auto it = std::lower_bound(v.begin(), v.end(), x);
  if (it != v.end() && *it == x) return false;
  v.insert(it, x);
  return true;
}
inline bool sv_erase(vector<int>& v, int x) {
  auto it = std::lower_bound(v.begin(), v.end(), x);
  if (it == v.end() || *it != x) return false;
  v.erase(it);
  return true;
}
inline bool sv_has(const vector<int>& v, int x) {
  return std::binary_search(v.begin(), v.end(), x);
}

// Fast whitespace-separated integer reader for large text files.
struct FastReader {
  FILE* f = nullptr;
  vector<char> buf;
  size_t len = 0, pos = 0;
  explicit FastReader(const string& path) : buf(1 << 22) {
    f = fopen(path.c_str(), "rb");
  }
  ~FastReader() {
    if (f) fclose(f);
  }
  bool ok() const { return f != nullptr; }
  int getc_() {
    if (pos == len) {
      len = fread(buf.data(), 1, buf.size(), f);
      pos = 0;
      if (len == 0) return -1;
    }
    return buf[pos++];
  }
  bool next_ll(long long& x) {
    int c;
    do {
      c = getc_();
      if (c < 0) return false;
    } while (c == ' ' || c == '\t' || c == '\n' || c == '\r');
    bool neg = false;
    if (c == '-') {
      neg = true;
      c = getc_();
    }
    long long v = 0;
    while (c >= '0' && c <= '9') {
      v = v * 10 + (c - '0');
      c = getc_();
    }
    x = neg ? -v : v;
    return true;
  }
};

// Union-find with per-root "top node" and pending-children lists, used to
// build merge forests level by level. Elements are vertex ids in [0, n).
struct LevelUF {
  vector<int> p, sz, top;
  vector<vector<int>> pend;
  vector<uint32_t> st;
  uint32_t cur = 1;
  void ensure(size_t n) {
    if (p.size() < n) {
      p.resize(n);
      sz.resize(n);
      top.resize(n);
      pend.resize(n);
      st.resize(n, 0);
    }
  }
  void next() {
    if (++cur == 0) {
      std::fill(st.begin(), st.end(), 0);
      cur = 1;
    }
  }
  bool has(int x) const { return st[x] == cur; }
  void make(int x, int topnode = -1) {
    st[x] = cur;
    p[x] = x;
    sz[x] = 1;
    top[x] = topnode;
    pend[x].clear();
  }
  int find(int x) {
    while (p[x] != x) {
      p[x] = p[p[x]];
      x = p[x];
    }
    return x;
  }
  // Unites the sets of a and b. Pre-existing tops become pending children.
  int unite(int a, int b) {
    a = find(a);
    b = find(b);
    if (a == b) return a;
    if (sz[a] < sz[b]) std::swap(a, b);
    if (top[a] != -1) {
      pend[a].push_back(top[a]);
      top[a] = -1;
    }
    if (top[b] != -1) {
      pend[b].push_back(top[b]);
      top[b] = -1;
    }
    if (pend[a].size() < pend[b].size()) pend[a].swap(pend[b]);
    pend[a].insert(pend[a].end(), pend[b].begin(), pend[b].end());
    pend[b].clear();
    p[b] = a;
    sz[a] += sz[b];
    return a;
  }
};

}  // namespace sach
