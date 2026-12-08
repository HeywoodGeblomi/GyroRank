# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.3.0] - 2026-12-08

Release notes for the dominance-rule work merged in [#12](https://github.com/HeywoodGeblomi/GyroRank/pull/12), [#13](https://github.com/HeywoodGeblomi/GyroRank/pull/13), and [#14](https://github.com/HeywoodGeblomi/GyroRank/pull/14). The CMake project version moves from 0.2.0 to 0.3.0. The `docker-compose.yml` image tag, left at `gyorank:0.1.0` when the project version became 0.2.0, is now `gyorank:0.3.0`.

### Changed

**Default tie handling changed.** For two or more objectives, calls that do not pass a rule now use `weak_dominance_lower`. `q` dominates `p` when `q.x <= p.x && q.y <= p.y` and the inequality is strict in at least one coordinate. Identical points do not dominate each other. Identical `(x, y)` pairs are batched together before they are inserted, the same batching PrymGyroSort uses.

`gyro_code_v1` is the previous rule, still available by name: `q` dominates `p` when `q.x < p.x && q.y <= p.y`, and the whole equal-x group is batched before it is inserted. Under that rule, rows that share an `x` value do not dominate each other, even when their `y` values differ.

Ranks and fronts can differ for inputs where rows share an `x` value and have different `y` values. A same-`x` row with a strictly smaller `y` is now a dominator, so it can push the other row off rank 1 and out of the front. The capped housing fixture is one such input: the rank-1 front has 31 rows under the default rule and 32 under `gyro_code_v1` (the extra row is `H01566`).

Caller code still compiles. `DominanceRule` is a default argument on `execute_gyro_rank` and `exact_rank_2d_fenwick`, so a call site written for 0.2.0 keeps compiling and gets the new ranks. There is no compile error to flag the change. Rebuild and compare any result that can contain equal-`x`, unequal-`y` rows.

To opt back into `gyro_code_v1`, pass `gyro::DominanceRule::GyroCodeV1`. On `execute_gyro_rank` the rule is the last parameter, after `dom_out`, the memory-pressure flag, and the optional certificate:

```cpp
gyro::execute_gyro_rank(matrix, n, m, ranks, dom,
                        /*memory_pressure=*/false,
                        /*cert=*/nullptr,
                        gyro::DominanceRule::GyroCodeV1);
```

`exact_rank_2d_fenwick` takes the rule directly:

```cpp
gyro::exact_rank_2d_fenwick(matrix, n, m, ranks, dom,
                            gyro::DominanceRule::GyroCodeV1);
```

A certificate checked under the legacy rule carries `dominance gyro_code_v1`. `check_front` dispatches on that id.

`M == 1` is unchanged either way: `q` dominates `p` when `q.x < p.x`.

### Added

- Opt-in front certificates ([#12](https://github.com/HeywoodGeblomi/GyroRank/pull/12)). `execute_gyro_rank` takes an optional `FrontCertificate*`. Leave it null and the call writes only ranks and `dom_out`. When it is set, the call also records the rank-1 front and one dominating row index for every other point, under the active rule. The witness stored by the producer is the dominating row with the greatest original index. The checker accepts any one witness that dominates that row under the certificate's rule id. The standalone verifier is `tools/check_front` (`include/gyro_front_check.hpp`). It does not include `gyro_rank.hpp`, and it does not recompute Fenwick layer ranks. `emit_front_cert` writes the text certificate. `check_front` exits 0 on accept, 1 on reject, and 2 on usage or I/O errors.
- Housing parity fixture ([#14](https://github.com/HeywoodGeblomi/GyroRank/pull/14)). `tests/fixtures/housing_10k_capped.csv` is the 10,000-row capped California housing slice (sha256 `46ebf512a8b6f169ff3de79dd51fafd33b27d6152a9cfed6297d0324d8418216`). Row `i` is id `H` plus five digits. `tests/housing_tie.cpp` pins both fronts: 31 rows under `weak_dominance_lower` (rank-vector identity `22cc811f06d78cf00792d4ccf941e96a09cd62b26170d9e58a93bcbc722fa67a`), and those 31 plus `H01566` under `gyro_code_v1`.

## [0.2.0] - 2026-09-11

Previous CMake project version (`d6bbe77`, "Collapse GyroRank to Fenwick 2-D + identity"). This file did not exist yet, so changes before 0.3.0 are not itemized. 0.2.0 was not tagged. The only git tag is `v0.1.0` (2026-08-02), on the commit that introduced `project(GyroRank VERSION 0.1.0)`.

[0.2.0]: https://github.com/HeywoodGeblomi/GyroRank/commit/d6bbe77a52a9d2b2692459c225f1cfbe73d9db10
