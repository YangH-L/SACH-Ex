# External baselines: DynamicICS

`tools/bench_dynics.cpp` runs two influential-community index maintenance baselines on the projected
graphs of our meta-paths, with the projected edge changes produced by our delta projection:

* **ICD-order** (`OrdDynamic`) by Sun et al., *Dynamic Influential Community Search*, PACMMOD 4(1),
  2026, DOI 10.1145/3786644;
* **ICP-Index maintenance** (`ICPDynamic`) by Li et al., PVLDB 8(5), 2015, as implemented in the same
  code base.

The source code of DynamicICS is **not** included in this repository, and neither is a patch file,
because we could not find a licence that permits redistribution. To build `bin/bench_dynics`, obtain
the DynamicICS source from its authors, place it so that `CMakeLists.txt` lies directly under
`third_party/DynamicICS/`, apply the changes below, and run `make` (the Makefile builds
`bin/bench_dynics` only when that directory exists). Do not run the prebuilt binaries
`run/main` and `run/checker` shipped with the upstream archive.

## Changes made for our experiments

None of these changes alters the algorithms; they fix crashes or stale state that appear when
updates are interleaved, and they align the build with ours.

1. **Build flags.** The upstream CMake file enables the address and undefined-behaviour sanitizers
   and no optimization. We remove both sanitizers and compile with `-O3 -march=native`, the flags
   used for our own code.
2. **Index arrays when `k_max` grows (`Index::computeTree`, `Index::recompute`).** When the maximum
   core number increases during updates, the per-level component lists can be appended to instead of
   cleared, and the per-vertex parent arrays can be shorter than the level being written. We resize
   both arrays to the required level before writing and clear the level's list.
3. **Stale core test in `ICPDynamic`.** The code uses the length of a per-vertex array as a proxy for
   "core number at least k", but the array is not shortened when a deletion lowers the core number,
   so neighbours that left the k-core still count and required recomputations are skipped. We test
   the current core number directly in the insertion search, in the recomputation check and in the
   deletion, and resize the array on recomputation.
4. **`OrdDynamic` with interleaved insertions and deletions.**
   * In the insertion routine, two code paths assign a vertex its level without recording its
     predecessor, which the deletion routine later reads; we record it in both places, as a third
     code path of the same routine already does.
   * When the top k-core becomes empty after a deletion, the order structure of that level is
     popped without updating `k_max` and the matching timing array; we update both.
   * Three assertions in the deletion routine require that a vertex is not yet queued, although the
     surrounding code already handles that case; we replace them by the same "push if not queued"
     check.
5. **In-memory initialization.** We add an `initMem()` method to `Dynamic`, `ICPDynamic` and
   `OrdDynamic` that does what `init(path)` does after the index is computed, without writing the
   graph to disk (the upstream writer truncates weights to six digits).

With these changes, the maintained indexes of both baselines agree with indexes rebuilt from scratch
on all (k, v) pairs that we compared (see the paper). ICD-order still fails an upstream assertion on
one configuration of the paper (Douban Movie, mixed stream, B = 100), deterministically for all three
seeds; the paper reports it as such.
