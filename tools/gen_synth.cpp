// Synthetic bibliographic HIN (schema Author - Paper - Venue / Term) for the
// scalability experiments.
//
//   gen_synth <out_dir> <num_papers> [seed=7]
//
// Authors per paper: 1 + floor(Exp(mean 1.5)), at most 6; each slot is a new
// author with probability 0.35 (while ids remain), otherwise an existing
// author chosen by preferential attachment. One venue per paper (Zipf 1.0 over
// 2000 venues) and 3-6 terms (Zipf 1.05 over 50000 terms).
// Significance: authors log(1 + #papers) + 0.3 U, venues log(1 + #papers).
// Output: generic format (types.txt, nodes.txt, edges.txt, weights.txt).
#include <sys/stat.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

struct Zipf {
  std::vector<double> cdf;
  Zipf(int n, double s) : cdf(n) {
    double acc = 0;
    for (int i = 0; i < n; ++i) {
      acc += 1.0 / std::pow(i + 1.0, s);
      cdf[i] = acc;
    }
    for (auto& c : cdf) c /= acc;
  }
  int draw(std::mt19937_64& r) {
    double u = std::uniform_real_distribution<double>(0, 1)(r);
    return int(std::lower_bound(cdf.begin(), cdf.end(), u) - cdf.begin());
  }
};

int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: %s <out_dir> <num_papers> [seed]\n", argv[0]);
    return 1;
  }
  std::string out = argv[1];
  long NP = atol(argv[2]);
  uint64_t seed = argc > 3 ? atoll(argv[3]) : 7;
  mkdir(out.c_str(), 0755);
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> U(0, 1);
  const long NA = (long)(0.6 * NP) + 10, NV = 2000, NT = 50000;
  Zipf zv(NV, 1.0), zt(NT, 1.05);
  // ids: authors [0,NA), papers [NA,NA+NP), venues, terms
  const long oP = NA, oV = NA + NP, oT = NA + NP + NV, N = NA + NP + NV + NT;
  std::vector<long> pool;  // one entry per authorship (preferential attachment)
  std::vector<int> apapers(NA, 0), vpapers(NV, 0);
  long next_author = 0;
  FILE* fe = fopen((out + "/edges.txt").c_str(), "w");
  if (!fe) {
    perror("edges.txt");
    return 1;
  }
  std::vector<long> auth;
  for (long p = 0; p < NP; ++p) {
    int na = 1 + (int)std::floor(-std::log(1 - U(rng)) * 1.5);
    if (na > 6) na = 6;
    auth.clear();
    for (int i = 0; i < na; ++i) {
      long a;
      if (pool.empty() || (U(rng) < 0.35 && next_author < NA)) {
        if (next_author >= NA) a = pool[rng() % pool.size()];
        else a = next_author++;
      } else {
        a = pool[rng() % pool.size()];
      }
      if (std::find(auth.begin(), auth.end(), a) != auth.end()) continue;
      auth.push_back(a);
    }
    for (long a : auth) {
      fprintf(fe, "%ld %ld\n", a, oP + p);
      pool.push_back(a);
      apapers[a]++;
    }
    int v = zv.draw(rng);
    vpapers[v]++;
    fprintf(fe, "%ld %ld\n", oP + p, oV + v);
    int nt = 3 + (int)(rng() % 4);
    std::vector<int> ts;
    for (int i = 0; i < nt; ++i) {
      int t = zt.draw(rng);
      if (std::find(ts.begin(), ts.end(), t) != ts.end()) continue;
      ts.push_back(t);
      fprintf(fe, "%ld %ld\n", oP + p, oT + t);
    }
  }
  fclose(fe);
  FILE* ft = fopen((out + "/types.txt").c_str(), "w");
  fprintf(ft, "0 A\n1 P\n2 V\n3 T\n");
  fclose(ft);
  FILE* fn = fopen((out + "/nodes.txt").c_str(), "w");
  for (long i = 0; i < N; ++i) fprintf(fn, "%ld %d\n", i, i < oP ? 0 : i < oV ? 1 : i < oT ? 2 : 3);
  fclose(fn);
  FILE* fw = fopen((out + "/weights.txt").c_str(), "w");
  for (long a = 0; a < NA; ++a) fprintf(fw, "%ld %.6f\n", a, std::log(1.0 + apapers[a]) + 0.3 * U(rng));
  for (long v = 0; v < NV; ++v) fprintf(fw, "%ld %.6f\n", oV + v, std::log(1.0 + vpapers[v]));
  fclose(fw);
  fprintf(stderr, "authors used %ld / %ld, papers %ld, venues %ld, terms %ld\n", next_author, NA, NP,
          NV, NT);
  return 0;
}
