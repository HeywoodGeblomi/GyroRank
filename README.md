# GyroRank

Current version: **0.3.0**. Release notes are in [CHANGELOG.md](CHANGELOG.md).

Given a table of points and numeric objectives, this repository is a single C++ header that assigns exact 2-D weak-dominance ranks with a Fenwick tree (one objective is ordinary layer rank; two or more objectives use the first two columns).

### Quickstart

```bash
# Optional: official Orson Peters pdqsort on the include path
curl -sL https://raw.githubusercontent.com/orlp/pdqsort/master/pdqsort.h -o pdqsort.h
g++ -O3 -std=c++17 -march=native -Iinclude examples/demo.cpp -o demo
./demo
g++ -O2 -std=c++17 -Iinclude tests/identity.cpp -o identity && ./identity
```

### Reproducible check

| Check | Command | Expected | Recorded (date, host, commit) |
| --- | --- | --- | --- |
|  |  |  |  |
|  |  |  |  |
|  |  |  |  |

Identity tests compare `execute_gyro_rank` to `exact_rank_2d_fenwick`. Record the identity-test exit status and commit here.

### Non-claims

The scope language already in this README, kept as is (from "Complexity"):

> No Lyapunov. No trading alpha. No χ. No second algebraic substrate. No claim of superiority to a hand-chosen Fenwick call.

There is no controller. A selector that cannot change ranks is not a part.

---

Exact 2-D Fenwick weak-dominance ranking. One header. M=1 is layer rank. M≥2 is FenwickMax + FenwickSum on the first two objectives. Identity tests compare `execute_gyro_rank` to `exact_rank_2d_fenwick`. There is no controller. A selector that cannot change ranks is not a part.

Derived from the TDPSK Ranking Kernel lineage (pooled Fenwick, exact subquadratic 2-D ranking).

## Usage

```cpp
#include "gyro_rank.hpp"

std::vector<double> matrix(n * m);   // row-major, n points × m objectives
std::vector<int32_t> ranks(n), dom(n);

gyro::execute_gyro_rank(matrix.data(), n, m, ranks.data(), dom.data());
```

## Front certificate (opt-in)

`execute_gyro_rank` takes an optional `FrontCertificate*`. Leave it null and the rank and `dom_out` arrays are whatever the active dominance rule writes. The default rule is `weak_dominance_lower`. Pass `DominanceRule::GyroCodeV1` to rank and certify with the legacy equal-x batch instead.

```
weak_dominance_lower, M = 1:  q dominates p  iff  q.x < p.x
weak_dominance_lower, M ≥ 2:  q dominates p  iff  q.x ≤ p.x && q.y ≤ p.y
                               && (q.x < p.x || q.y < p.y)
gyro_code_v1, M ≥ 2:           q dominates p  iff  q.x < p.x && q.y ≤ p.y
```

Columns past the second are ignored. Identical points do not dominate each other. The witness for a dropped row is the dominating row with the greatest original index. The checker accepts any one witness that dominates that row under the certificate's rule id.

```cpp
gyro::FrontCertificate cert;
gyro::execute_gyro_rank(matrix.data(), n, m, ranks.data(), dom.data(), false, &cert);
gyro::execute_gyro_rank(matrix.data(), n, m, ranks.data(), dom.data(), false, &cert,
                        gyro::DominanceRule::GyroCodeV1);
```

Text form (`include/gyro_front_check.hpp`). `dominance` is `weak_dominance_lower` or `gyro_code_v1`:

```
gyro_front_cert 1
dominance weak_dominance_lower
n <n>
m <m>
front <count> <id>...
dropped <count>
<dropped_id> <witness_id>
...
```

Ids are row indices into the same matrix `ranks_out` uses. `points.txt` is `<n> <m>` followed by `n*m` doubles, row-major.

The checker is a separate header and program. It does not include `gyro_rank.hpp`. `check_front` dispatches on the rule id. Witness checks are O(n). The claim that every front row is undominated is a direct check: O(n) minimum for M = 1, and an O(n log n) sweep for M ≥ 2. `gyro_code_v1` sorts by x and updates the running minimum y only after each equal-x group. `weak_dominance_lower` sorts by (x, y) and updates that minimum only after each identical (x, y) group. The test oracle is a separate O(n²) scan; the checker does not use it.

```bash
g++ -O2 -std=c++17 -Iinclude tools/emit_front_cert.cpp -o emit_front_cert
g++ -O2 -std=c++17 -Iinclude tools/check_front.cpp -o check_front
g++ -O2 -std=c++17 -Iinclude tests/front_cert.cpp -o front_cert_test && ./front_cert_test

./emit_front_cert points.txt cert.txt
./check_front points.txt cert.txt
# accept
# or: reject: <reason>
```

`n = 0` is an empty certificate. `m = 0` with `n > 0` is the ranker's no-op and produces no certificate.

PrymGyroSort seals a front by hashing the full int32 rank vector (`identity_sha256` in `report.json`). This certificate does not carry that hash. The shared rule id is `weak_dominance_lower`: symmetric weak dominance, lower-is-better on both axes, the relation named in PrymGyroSort's ranking note and score-contract sense. Their kernel batches identical `(x, y)` pairs; this default does the same. `gyro_code_v1` stays the legacy equal-x batch and is still accepted by the checker under that id. A certificate tagged with any other id is rejected.

`check_front` exits 0 on accept, 1 on reject, and 2 on usage or I/O errors.

`tests/fixtures/housing_10k_capped.csv` is the capped California housing slice from PrymGyroSort `docs/stranger/SOURCE.md` (sha256 `46ebf512…`, 10000 rows, both columns higher-is-better). Row `i` is id `H` plus five digits. Under `weak_dominance_lower` the rank-1 front has 31 ids and identity `22cc811f…`. Under `gyro_code_v1` that front also contains `H01566`. `tests/housing_tie.cpp` pins both fronts, the weak-rule hash, and the checker accepting the emitted certificate only under `weak_dominance_lower`.

## Complexity

| M | Path      | Time       | Aux space | Notes |
|---|-----------|------------|-----------|-------|
| 1 | Rank1D    | O(N log N) | O(N)      | exact |
| ≥2 | Fenwick2D | O(N log N) | Θ(N)      | first two objectives |

No Lyapunov. No trading alpha. No χ. No second algebraic substrate. No claim of superiority to a hand-chosen Fenwick call.

## License

Licensed under the **MIT License** (see [LICENSE](LICENSE)).

Copyright (c) 2026 Heywood Geblomi.

The earlier AGPLv3 + paid commercial dual license has been replaced by MIT (see [COMMERCIAL.md](COMMERCIAL.md)). Third-party notes are in [NOTICE](NOTICE).

## Credits

TDPSK Ranking Kernel templates · Orson Peters pdqsort
