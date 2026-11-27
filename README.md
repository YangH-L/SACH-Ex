# SACH-Ex: significant community search and index maintenance in dynamic HINs

English | [简体中文](README.zh-CN.md)

C++17 implementation (header-only library + experiment driver) of the
algorithms of the extended SACH paper:

* online search: Basic, HSCQ (factorized local search with early termination),
  HSCAQ (HSCQ with component and core reuse);
* indexes: HSCI (merge forests of the k-significance numbers, union-find
  construction; the recursive-peeling construction of the conference version
  is included as a baseline) and HSCCI (run-length significance profiles +
  factorized projection);
* exact maintenance of both indexes under batches of edge insertions and
  deletions, vertex insertions and deletions and significance changes:
  delta projection, core maintenance with adaptive recomputation,
  DownProp/UpRegion for the significance numbers, forest repair with fast
  paths (path merges, connectivity certificates, in-place relocation),
  level-bounded dirty regions and hybrid fallbacks: a work budget for each
  significance phase of a level (half a pass over the level), and, for
  batches of at least 100 updates that change more than 2% of the
  significance numbers, bulk recomputation of all significance numbers and
  forests; large batches whose cost, predicted from the previous large
  batches, exceeds a recomputation are recomputed directly (`large_min`,
  `bulk_ratio`, `adaptive_batch` in `src/index.h`).

## Layout

| Path | Content |
|---|---|
| `src/common.h` | timers, markers, sorted-vector sets, union-find with merge-forest support |
| `src/hin.h` | HIN storage and loader, meta-paths, factorized projection (R, Anc), projected graph |
| `src/core.h` | core decomposition (bucket peeling), subcore core maintenance |
| `src/sigma.h` | k-significance numbers by peeling |
| `src/online.h` | Basic, HSCQ, HSCAQ |
| `src/index.h` | HSCI, HSCCI, and their maintenance |
| `src/brute.h` | brute-force references used by the tests |
| `tools/sach_exp.cpp` | experiment driver (`census`, `stats`, `build`, `query`, `effect`, `maint`, `stability`, `community`) |
| `tools/convert_public.py` | converter for the public HIN collection (Douban Movie/Book, Yelp, LastFM, AMiner, DBLP-S, Amazon, MovieLens) with real significance values |
| `tools/convert_hinjava.cpp` | converter for the HIN-JAVA format of the conference version (IMDB, DBLP, Foursquare, PubMed) |
| `tools/gen_synth.cpp` | synthetic bibliographic HIN generator (author-paper-venue-term) |
| `tests/test_main.cpp` | randomized correctness tests (static and dynamic, every configuration) |
| `scripts/*.sh` | experiment scripts; `scripts/plots.py` produces the paper's tables and figures; `scripts/case_study.py` the AMiner case study |

## Build and test

```
make            # bin/sach_exp, bin/gen_synth, bin/convert_hinjava, tests/test_main
make test       # ./tests/test_main 100 4 -> "ALL TESTS PASSED"
```

The tests compare every query answer of every index with brute force on small
random HINs, and every maintained index (significance numbers, core numbers,
forest node counts and query answers) with an index rebuilt from scratch after
every random update batch, for all maintenance configurations. Requires
g++ >= 9. Python 3 with pandas and matplotlib is needed only for the plots.

## Data

A dataset is a directory with

```
types.txt    <type_id> <type_code>        (ids 0..T-1)
nodes.txt    <node_id> <type_id>          (ids 0..n-1)
edges.txt    <u> <v>                      (undirected)
weights.txt  <node_id> <significance>
```

Meta-paths are written with type codes, e.g. `A-P-A`, `A-M-D-M-A`.

The datasets are not redistributed here; they come from the following sources.

* Public HINs (Douban Movie, Douban Book, Yelp, LastFM, AMiner, DBLP-S, Amazon, MovieLens):
  clone
  `https://github.com/librahu/HIN-Datasets-for-Recommendation-and-Network-Embedding`
  (the paper uses commit `cc05c48`) and run `python3 -I tools/convert_public.py <clone_dir> <data_dir>`. The
  significance of each type is documented in the script (mean ratings, play
  counts, numbers of papers) and each output has a `meta.json` and an
  `idmap.txt` (new id, type, original id).
* Conference-version HINs (HIN-JAVA format, `vertex.txt`/`graph.txt`):
  `bin/convert_hinjava <in_dir> <out_dir> <codes> deg` with codes
  IMDB `M,A,D,W`, DBLP `P,A,V,T`, Foursquare `R,U,V,C`, PubMed `G,D,C,S`
  (`deg`: significance = number of incident edges; `orig`: `weight.txt`).
  We use the directory names `imdb`, `pubmed`, `dblp_full`, `foursquare`.
* Synthetic: `bin/gen_synth <out_dir> <num_papers> [seed]`.

## Running the experiments

```
export DATA=/path/to/data OUT=results RAW=/path/to/public_hin_clone
bash scripts/run_all.sh        # or the individual scripts below
#   run_census.sh   meta-path census (all meta-paths with half path <= 2 hops)
#   run_static.sh   dataset statistics, construction incl. recursive peeling, sizes
#   run_build64.sh  construction with K = 64 (index sizes and times of the final code)
#   run_query.sh    query efficiency and effectiveness
#   run_maint.sh    maintenance: all update types and batch sizes
#   run_ablation.sh forest-repair ablations
#   run_dist.sh     significance distributions (real / ind / corr / anti)
#   run_scale.sh    synthetic HINs up to ~88M edges (12M papers, needs > 10 GB of memory)
#   run_extra.sh    community drift over update streams, AMiner case study
python3 -I scripts/plots.py results paper   # tables (paper/tables) and figures (paper/figures)
python3 -I scripts/summarize.py results     # summary numbers quoted in the text
```

Options of the scripts (environment variables): `run_maint.sh` runs every
update type at every batch size for the two pairs of the maintenance figure
(`FULL_PAIRS`), every update type at B = 1 plus mixed streams at every batch
size for the other pairs, and mixed streams only on DBLP and Foursquare;
`FULL=1` runs the full grid everywhere. Runs already recorded in
`maint.csv` are skipped, so an interrupted script can be restarted.
`run_query.sh` uses `BUDGET` (seconds per online algorithm and k, default 10)
and `NQ_ONLINE` (default 10), and on DBLP and Foursquare `NQ_BIG` timed
queries (default 10) for the values of k in `KS_BIG` (default 8,32);
`run_maint.sh` can be split into shards that run in parallel: `ONLY` restricts
it to a list of datasets and `MAINT_CSV` names its output, e.g.
`ONLY="foursquare" MAINT_CSV=maint_s1 bash scripts/run_maint.sh`; merge the
shards with `python3 -I scripts/merge_csv.py $OUT/maint.csv $OUT/maint_s*.csv`.
`run_dist.sh` and `run_scale.sh` measure query times only with `QUERY=1`;
`run_scale.sh` takes `SIZES` (numbers of papers), `BATCHES` and `APAPA_MAX`.
`touch $OUT/HOLD` pauses the scripts between two runs.

Every command appends rows to `results/<name>.csv` and logs to
`results/<name>.log`; progress is in `results/run.log`. Driver examples:

```
bin/sach_exp DATA/douban_movie query --mp A-M-D-M-A --ks 4,8,16,32,64 --nq 100 --nq_online 10 --budget 30
bin/sach_exp DATA/aminer maint --mp A-P-A --ops mix --batch 10 --nb 20 --kcap 64 \
             --modes inc,hscci,comp,rebuild,rebuild_c --verify
```

`--ops` is one of `ins del wgt vins vdel mix`. `--modes`: `inc` (HSCI
maintenance), `hscci` (HSCCI maintenance), `comp` (recomputation of the
affected k-core components), `rebuild`/`rebuild_c` (rebuild HSCI/HSCCI from
scratch), and the ablations `nocert` (no fast paths), `inc_full`
(ancestor-closed dirty marking) and `tree` (rebuild every affected tree).
`--verify` compares the maintained index with a rebuilt one after the stream
and prints `mismatches=0` on stderr.

## Notes for reproducing on a server

The numbers in the paper come from a server with two AMD EPYC 7542 processors and
64 GB of memory (Ubuntu 22.04, g++ 11.4; `results_m/ENV.txt`). All runs are
single-threaded; at most two experiments ran concurrently, each pinned to its own
physical core with `taskset`, on the same NUMA node and in different core complexes.
Time limits are set in the scripts (`--budget` for the online algorithms,
`--peel_budget` for recursive peeling, and one hour per configuration and method for
maintenance) and are checked between steps, so a stopped run can exceed its budget
slightly; a negative time in `build.csv` means "not finished within the budget".

## Data behind the paper

`results_m/` holds the data of every table and figure of the paper, one row per configuration
(numeric columns are means over the available seeds, `n_seeds` gives their number; `maint_raw.csv`
and `dyn.csv` keep one row per run). It was built by `scripts/aggregate_m.py` from the raw server
runs with seeds 7, 8 and 9, which are not included. The scalability data come from an earlier run
of the same experiment. To regenerate the tables, figures and the numbers quoted in the text:

```bash
python3 -I scripts/plots_14p.py results_m <paper_dir>    # main-text tables and figures (14-page version)
python3 -I scripts/plots.py results_m <paper_dir>        # tables and figures of the earlier 16-page layout
python3 -I scripts/plots_m_extra.py results_m <paper_dir> # supplementary tables of baselines, replay, sensitivity, correlation, latency
python3 -I scripts/numbers_m.py results_m                # numbers quoted in the experiments section
```

`numbers_m.txt` and `numbers_extra_m.txt` are the outputs of the last two commands.

## External baselines

`tools/bench_dynics.cpp` runs ICD-order and ICP-Index maintenance from the DynamicICS code of
Sun et al. Their source is not included; see `third_party/README_DynamicICS.md` for how to obtain
and build it and for the changes we made.

## License

The SACH-Ex software and its accompanying documentation are licensed under the [MIT License](LICENSE).

## Citation

<!-- TODO: add the journal reference once available. -->
Y. Liu, F. Guo, Y. Guo, Y. Zhao, H. Shen, and X. Cheng. Significant Community Search and Index
Maintenance in Dynamic Heterogeneous Information Networks. Extended version of
"SACH: Significant-Attributed Community Search in Heterogeneous Information Networks", ICDE 2024.
