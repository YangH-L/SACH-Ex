// Converts a dataset in the HIN-JAVA format (vertex.txt, graph.txt and
// optionally weight.txt) into the generic format used by sach_exp.
//
//   convert_hinjava <in_dir> <out_dir> <codes> <orig|deg>
//
// vertex.txt: "id type" per line (ids contiguous from 0, type = 0-based index
//             into <codes>, e.g. "M,A,D,W" for IMDB).
// graph.txt:  "id nbr eid nbr eid ..." (neighbours at even positions).
// weight.txt: "id value" (orig) - otherwise the significance is the number of
//             incident edges (deg).
#include <sys/stat.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char** argv) {
  if (argc < 5) {
    fprintf(stderr, "usage: %s <in_dir> <out_dir> <codes e.g. M,A,D,W> <orig|deg>\n", argv[0]);
    return 1;
  }
  std::string in = argv[1], out = argv[2], codes = argv[3], wmode = argv[4];
  std::vector<std::string> names;
  {
    std::stringstream ss(codes);
    std::string t;
    while (std::getline(ss, t, ',')) names.push_back(t);
  }
  std::vector<int> type;
  {
    std::ifstream f(in + "/vertex.txt");
    if (!f) {
      fprintf(stderr, "cannot open %s/vertex.txt\n", in.c_str());
      return 1;
    }
    // ids may appear in any order but must form 0..n-1
    long id;
    int t;
    std::vector<std::pair<long, int>> vt;
    while (f >> id >> t) {
      if (t < 0 || t >= (int)names.size()) {
        fprintf(stderr, "type %d out of range for codes %s\n", t, codes.c_str());
        return 1;
      }
      vt.push_back({id, t});
    }
    std::sort(vt.begin(), vt.end());
    for (size_t i = 0; i < vt.size(); ++i) {
      if (vt[i].first != (long)i) {
        fprintf(stderr, "vertex ids must be 0..n-1 (got %ld at rank %zu)\n", vt[i].first, i);
        return 1;
      }
      type.push_back(vt[i].second);
    }
  }
  const long n = (long)type.size();
  std::vector<std::pair<int, int>> E;
  {
    std::ifstream f(in + "/graph.txt");
    if (!f) {
      fprintf(stderr, "cannot open %s/graph.txt\n", in.c_str());
      return 1;
    }
    std::string line;
    while (std::getline(f, line)) {
      std::stringstream ss(line);
      long u, x;
      if (!(ss >> u)) continue;
      int pos = 0;
      while (ss >> x) {
        if (pos % 2 == 0 && x != u && x >= 0 && x < n && u >= 0 && u < n)
          E.push_back({(int)std::min(u, x), (int)std::max(u, x)});
        ++pos;
      }
    }
  }
  std::sort(E.begin(), E.end());
  E.erase(std::unique(E.begin(), E.end()), E.end());
  std::vector<double> w(n, 0);
  if (wmode == "orig") {
    std::ifstream f(in + "/weight.txt");
    if (!f) {
      fprintf(stderr, "cannot open %s/weight.txt\n", in.c_str());
      return 1;
    }
    long id;
    double x;
    while (f >> id >> x)
      if (id >= 0 && id < n) w[id] = x;
  } else if (wmode == "deg") {
    for (auto& e : E) {
      w[e.first] += 1;
      w[e.second] += 1;
    }
  } else {
    fprintf(stderr, "weight mode must be orig or deg\n");
    return 1;
  }
  mkdir(out.c_str(), 0755);
  FILE* ft = fopen((out + "/types.txt").c_str(), "w");
  for (size_t i = 0; i < names.size(); ++i) fprintf(ft, "%zu %s\n", i, names[i].c_str());
  fclose(ft);
  FILE* fn = fopen((out + "/nodes.txt").c_str(), "w");
  for (long i = 0; i < n; ++i) fprintf(fn, "%ld %d\n", i, type[i]);
  fclose(fn);
  FILE* fe = fopen((out + "/edges.txt").c_str(), "w");
  for (auto& e : E) fprintf(fe, "%d %d\n", e.first, e.second);
  fclose(fe);
  FILE* fw = fopen((out + "/weights.txt").c_str(), "w");
  for (long i = 0; i < n; ++i) fprintf(fw, "%ld %.6g\n", i, w[i]);
  fclose(fw);
  std::vector<long> cnt(names.size(), 0);
  for (int t : type) cnt[t]++;
  printf("n=%ld m=%zu", n, E.size());
  for (size_t i = 0; i < names.size(); ++i) printf(" %s=%ld", names[i].c_str(), cnt[i]);
  printf("\n");
  return 0;
}
