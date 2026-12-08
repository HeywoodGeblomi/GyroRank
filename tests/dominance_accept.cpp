/**
 * Owner acceptance checks for weak_dominance_lower.
 *
 * 1. Diff gyro_code_v1 against weak_dominance_lower on the identity-harness
 *    inputs and the pinned certificate inputs. A rank, dom count, or rank-1
 *    membership may change only for a row that shares x with a different y,
 *    or that is weakly dominated by such a row. Ranks and dom counts may
 *    only stay or increase.
 * 2. check_front dispatches on the rule id. A same-x / smaller-y witness is
 *    accepted under weak_dominance_lower and rejected under gyro_code_v1.
 *    The both-on-front certificate is the opposite.
 * 3. Ranks and fronts match PrymGyroSort's published tie cases, book front,
 *    and book identity hash. That repo is not modified; the csv is a fixture
 *    copied from examples/book.csv.
 *
 * Build:
 *   g++ -O2 -std=c++17 -Wall -Wextra -Iinclude tests/dominance_accept.cpp -o dominance_accept \
 *       -DPRYM_BOOK_CSV=\"tests/fixtures/prym_book.csv\"
 */

#include "gyro_rank.hpp"
#include "gyro_front_check.hpp"

#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using gyro::DominanceRule;

static int g_failures = 0;

static void fail(const std::string& msg) {
    ++g_failures;
    std::cout << "FAIL " << msg << "\n";
}

static void pass(const std::string& msg) {
    std::cout << "PASS " << msg << "\n";
}

// --- identity-harness generators (same bodies and call order as tests/identity.cpp) ---

static void fill_random(std::vector<double>& mat, uint32_t n, uint32_t m, uint32_t& seed) {
    mat.resize(static_cast<size_t>(n) * m);
    for (uint32_t i = 0; i < n * m; ++i) mat[i] = gyro::lcg_uniform(seed);
}

static void fill_all_equal(std::vector<double>& mat, uint32_t n, uint32_t m, double v = 0.5) {
    mat.assign(static_cast<size_t>(n) * m, v);
}

static void fill_strict_inc_x(std::vector<double>& mat, uint32_t n, uint32_t m, uint32_t& seed) {
    mat.resize(static_cast<size_t>(n) * m);
    for (uint32_t i = 0; i < n; ++i) {
        mat[static_cast<size_t>(i) * m + 0] = static_cast<double>(i);
        for (uint32_t j = 1; j < m; ++j)
            mat[static_cast<size_t>(i) * m + j] = gyro::lcg_uniform(seed);
    }
}

static void fill_reversed_x(std::vector<double>& mat, uint32_t n, uint32_t m, uint32_t& seed) {
    mat.resize(static_cast<size_t>(n) * m);
    for (uint32_t i = 0; i < n; ++i) {
        mat[static_cast<size_t>(i) * m + 0] = static_cast<double>(n - 1 - i);
        for (uint32_t j = 1; j < m; ++j)
            mat[static_cast<size_t>(i) * m + j] = gyro::lcg_uniform(seed);
    }
}

static void fill_few_unique_y(std::vector<double>& mat, uint32_t n, uint32_t m, uint32_t& seed) {
    mat.resize(static_cast<size_t>(n) * m);
    for (uint32_t i = 0; i < n; ++i) {
        mat[static_cast<size_t>(i) * m + 0] = gyro::lcg_uniform(seed);
        mat[static_cast<size_t>(i) * m + 1] = static_cast<double>(gyro::lcg_next(seed) % 7);
        for (uint32_t j = 2; j < m; ++j)
            mat[static_cast<size_t>(i) * m + j] = gyro::lcg_uniform(seed);
    }
}

static bool weak_dom(const std::vector<double>& mat, uint32_t m, uint32_t q, uint32_t p) {
    if (q == p || m < 2) return false;
    const double qx = mat[static_cast<size_t>(q) * m];
    const double qy = mat[static_cast<size_t>(q) * m + 1];
    const double px = mat[static_cast<size_t>(p) * m];
    const double py = mat[static_cast<size_t>(p) * m + 1];
    return qx <= px && qy <= py && (qx < px || qy < py);
}

static void brute_layers(const std::vector<double>& mat, uint32_t n, uint32_t m,
                         std::vector<int32_t>& ranks) {
    ranks.assign(n, 1);
    if (m < 2 || n == 0) return;
    bool changed = true;
    for (uint32_t guard = 0; changed && guard < n + 1; ++guard) {
        changed = false;
        for (uint32_t i = 0; i < n; ++i) {
            int32_t best = 0;
            for (uint32_t j = 0; j < n; ++j) {
                if (!weak_dom(mat, m, j, i)) continue;
                if (ranks[j] > best) best = ranks[j];
            }
            int32_t want = best + 1;
            if (want > ranks[i]) {
                ranks[i] = want;
                changed = true;
            }
        }
    }
}

struct DiffStats {
    uint32_t rank_changes = 0;
    uint32_t dom_changes = 0;
    uint32_t front_changes = 0;
    uint32_t tie_rows = 0;
    uint32_t violations = 0;
    bool brute_ok = true;
};

static DiffStats audit(const std::string& name, const std::vector<double>& mat,
                       uint32_t n, uint32_t m, bool do_brute) {
    DiffStats st;
    std::vector<int32_t> old_r(n, 7), new_r(n, 7), old_d(n, 7), new_d(n, 7);
    const double* data = mat.empty() ? nullptr : mat.data();
    gyro::execute_gyro_rank(data, n, m, old_r.data(), old_d.data(), false, nullptr,
                            DominanceRule::GyroCodeV1);
    gyro::execute_gyro_rank(data, n, m, new_r.data(), new_d.data(), false, nullptr,
                            DominanceRule::WeakDominanceLower);

    std::vector<char> tie(n, 0);
    if (m >= 2) {
        for (uint32_t i = 0; i < n; ++i) {
            for (uint32_t j = i + 1; j < n; ++j) {
                double xi = mat[static_cast<size_t>(i) * m];
                double xj = mat[static_cast<size_t>(j) * m];
                double yi = mat[static_cast<size_t>(i) * m + 1];
                double yj = mat[static_cast<size_t>(j) * m + 1];
                if (xi == xj && yi != yj) {
                    tie[i] = 1;
                    tie[j] = 1;
                }
            }
        }
    }
    for (char t : tie)
        if (t) ++st.tie_rows;

    auto traced = [&](uint32_t p) {
        if (m < 2) return false;
        if (tie[p]) return true;
        for (uint32_t q = 0; q < n; ++q) {
            if (tie[q] && weak_dom(mat, m, q, p)) return true;
        }
        return false;
    };

    for (uint32_t i = 0; i < n; ++i) {
        if (new_r[i] < old_r[i] || new_d[i] < old_d[i]) {
            ++st.violations;
            if (st.violations <= 3) {
                fail(name + " row " + std::to_string(i) + " rank or dom decreased");
            }
        }
        const bool rank_diff = new_r[i] != old_r[i];
        const bool dom_diff = new_d[i] != old_d[i];
        const bool front_diff = (new_r[i] == 1) != (old_r[i] == 1);
        if (rank_diff) ++st.rank_changes;
        if (dom_diff) ++st.dom_changes;
        if (front_diff) ++st.front_changes;
        if ((rank_diff || dom_diff || front_diff) && !traced(i)) {
            ++st.violations;
            if (st.violations <= 3) {
                fail(name + " row " + std::to_string(i) +
                     " changed outside an equal-x unequal-y row and its dominated set");
            }
        }
    }

    if (do_brute && m >= 2) {
        std::vector<int32_t> brute;
        brute_layers(mat, n, m, brute);
        for (uint32_t i = 0; i < n; ++i) {
            if (brute[i] != new_r[i]) {
                st.brute_ok = false;
                fail(name + " brute layer " + std::to_string(brute[i]) + " != fenwick " +
                     std::to_string(new_r[i]) + " at " + std::to_string(i));
                break;
            }
        }
    }

    std::cout << "diff " << name << " n=" << n << " m=" << m
              << " tie_rows=" << st.tie_rows
              << " rank_changes=" << st.rank_changes
              << " dom_changes=" << st.dom_changes
              << " front_changes=" << st.front_changes
              << (st.violations ? " VIOLATION" : " ok")
              << (do_brute && m >= 2 ? (st.brute_ok ? " brute=match" : " brute=FAIL") : "")
              << "\n";
    return st;
}

static DiffStats expect_pair(const std::string& name, const std::vector<double>& mat,
                              const std::vector<int32_t>& old_expect,
                              const std::vector<int32_t>& new_expect) {
    const uint32_t n = static_cast<uint32_t>(old_expect.size());
    std::vector<int32_t> old_r(n), new_r(n), old_d(n), new_d(n);
    gyro::execute_gyro_rank(mat.data(), n, 2, old_r.data(), old_d.data(), false, nullptr,
                            DominanceRule::GyroCodeV1);
    gyro::execute_gyro_rank(mat.data(), n, 2, new_r.data(), new_d.data(), false, nullptr,
                            DominanceRule::WeakDominanceLower);
    std::ostringstream old_s, new_s;
    for (uint32_t i = 0; i < n; ++i) {
        if (i) {
            old_s << ',';
            new_s << ',';
        }
        old_s << old_r[i];
        new_s << new_r[i];
    }
    std::cout << "expected " << name << " old [" << old_s.str() << "] new [" << new_s.str() << "]\n";
    if (old_r != old_expect) fail(name + " legacy ranks are not the recorded gyro_code_v1 vector");
    if (new_r != new_expect) fail(name + " new ranks are not the recorded weak_dominance_lower vector");
    return audit(name, mat, n, 2, true);
}

// --- sha256, FIPS 180-4. Used only to recompute PrymGyroSort's published hash. ---

static uint32_t rotr(uint32_t x, uint32_t n) { return (x >> n) | (x << (32u - n)); }

static std::string sha256_hex(const uint8_t* msg, size_t len) {
    static const uint32_t K[64] = {
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
    uint32_t h[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                     0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
    const size_t pad = ((len + 1 + 8 + 63) / 64) * 64;
    std::vector<uint8_t> buf(pad, 0);
    if (len) std::memcpy(buf.data(), msg, len);
    buf[len] = 0x80;
    const uint64_t bits = static_cast<uint64_t>(len) * 8u;
    for (int i = 0; i < 8; ++i) buf[pad - 1 - i] = static_cast<uint8_t>(bits >> (8 * i));
    for (size_t off = 0; off < pad; off += 64) {
        uint32_t w[64];
        for (int i = 0; i < 16; ++i) {
            w[i] = (static_cast<uint32_t>(buf[off + 4 * i]) << 24) |
                   (static_cast<uint32_t>(buf[off + 4 * i + 1]) << 16) |
                   (static_cast<uint32_t>(buf[off + 4 * i + 2]) << 8) |
                   static_cast<uint32_t>(buf[off + 4 * i + 3]);
        }
        for (int i = 16; i < 64; ++i) {
            const uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            const uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        uint32_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
        for (int i = 0; i < 64; ++i) {
            const uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            const uint32_t ch = (e & f) ^ ((~e) & g);
            const uint32_t t1 = hh + S1 + ch + K[i] + w[i];
            const uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            const uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            const uint32_t t2 = S0 + maj;
            hh = g;
            g = f;
            f = e;
            e = d + t1;
            d = c;
            c = b;
            b = a;
            a = t1 + t2;
        }
        h[0] += a;
        h[1] += b;
        h[2] += c;
        h[3] += d;
        h[4] += e;
        h[5] += f;
        h[6] += g;
        h[7] += hh;
    }
    static const char* hexd = "0123456789abcdef";
    std::string out(64, '0');
    for (int i = 0; i < 8; ++i) {
        for (int b = 0; b < 4; ++b) {
            const uint8_t byte = static_cast<uint8_t>(h[i] >> (24 - 8 * b));
            out[static_cast<size_t>(i * 8 + b * 2)] = hexd[byte >> 4];
            out[static_cast<size_t>(i * 8 + b * 2 + 1)] = hexd[byte & 0xf];
        }
    }
    return out;
}

static std::string ranks_sha256(const std::vector<int32_t>& ranks) {
    std::vector<uint8_t> bytes(ranks.size() * 4);
    for (size_t i = 0; i < ranks.size(); ++i) {
        const uint32_t u = static_cast<uint32_t>(ranks[i]);
        bytes[4 * i] = static_cast<uint8_t>(u);
        bytes[4 * i + 1] = static_cast<uint8_t>(u >> 8);
        bytes[4 * i + 2] = static_cast<uint8_t>(u >> 16);
        bytes[4 * i + 3] = static_cast<uint8_t>(u >> 24);
    }
    return sha256_hex(bytes.data(), bytes.size());
}

static void check_published(const std::string& name, const std::vector<double>& mat,
                            const std::vector<int32_t>& published) {
    const uint32_t n = static_cast<uint32_t>(published.size());
    std::vector<int32_t> got(n), legacy(n);
    gyro::execute_gyro_rank(mat.data(), n, 2, got.data(), nullptr, false, nullptr,
                            DominanceRule::WeakDominanceLower);
    gyro::execute_gyro_rank(mat.data(), n, 2, legacy.data(), nullptr, false, nullptr,
                            DominanceRule::GyroCodeV1);
    std::vector<int32_t> brute;
    brute_layers(mat, n, 2, brute);
    bool match = got == published;
    bool brute_match = brute == got;
    std::cout << "prym " << name << " weak_dominance_lower " << (match ? "MATCH" : "DIFFER")
              << " brute " << (brute_match ? "MATCH" : "DIFFER")
              << " legacy_equal_x " << (legacy == published ? "same" : "differs") << "\n";
    if (!match) fail(name + " ranks differ from PrymGyroSort's published vector");
    if (!brute_match) fail(name + " fenwick ranks differ from the O(n^2) layer oracle");
    std::vector<uint32_t> front;
    for (uint32_t i = 0; i < n; ++i)
        if (got[i] == 1) front.push_back(i);
    std::vector<uint32_t> pub_front;
    for (uint32_t i = 0; i < n; ++i)
        if (published[i] == 1) pub_front.push_back(i);
    if (front != pub_front) fail(name + " front differs from the published rank-1 set");
}

int main() {
    std::cout << "=== 1. expected-value diff (gyro_code_v1 vs weak_dominance_lower) ===\n";
    if (sha256_hex(nullptr, 0) !=
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855") {
        fail("sha256 empty-vector self-check");
    }

    // Recorded literals. These are the rank vectors the two rules produce on
    // inputs that contain equal-x / unequal-y rows. They are not regenerated
    // from a dump; the test fails if either side moves.
    DiffStats total;
    auto add = [&](const DiffStats& s) {
        total.rank_changes += s.rank_changes;
        total.dom_changes += s.dom_changes;
        total.front_changes += s.front_changes;
        total.tie_rows += s.tie_rows;
        total.violations += s.violations;
        if (!s.brute_ok) total.brute_ok = false;
    };
    add(expect_pair("hand_2d",
                    {2, 2, 0, 1, 1, 1, 0, 3, 1, 0},
                    {3, 1, 2, 1, 1},
                    {3, 1, 2, 2, 1}));
    add(expect_pair("equal_x_smaller_y",
                    {0, 5, 0, 1},
                    {1, 1},
                    {2, 1}));
    add(expect_pair("equal_x_fan",
                    {1, 0, 1, 1, 1, 2, 1, 3, 1, 4},
                    {1, 1, 1, 1, 1},
                    {1, 2, 3, 4, 5}));
    add(expect_pair("negative_zero_same_x",
                    {-0.0, 1.0, 0.0, 2.0},
                    {1, 1},
                    {1, 2}));
    add(expect_pair("identical_pair_unchanged",
                    {1, 1, 1, 1},
                    {1, 1},
                    {1, 1}));
    add(expect_pair("equal_y_smaller_x_unchanged",
                    {0, 1, 2, 1},
                    {1, 2},
                    {1, 2}));
    add(expect_pair("mixed_identical_and_worse_y",
                    {0, 1, 0, 1, 0, 2, 1, 0},
                    {1, 1, 1, 1},
                    {1, 1, 2, 1}));

    uint32_t seed = 42;
    const uint32_t Ns[] = {64, 1000, 4095, 4096, 10000};
    for (uint32_t n : Ns) {
        std::vector<double> mat;
        fill_random(mat, n, 1, seed);
        add(audit("M1-random-N" + std::to_string(n), mat, n, 1, false));
        fill_all_equal(mat, n, 1);
        add(audit("M1-all-equal-N" + std::to_string(n), mat, n, 1, false));
        fill_strict_inc_x(mat, n, 1, seed);
        add(audit("M1-strict-inc-N" + std::to_string(n), mat, n, 1, false));
        fill_reversed_x(mat, n, 1, seed);
        add(audit("M1-reversed-N" + std::to_string(n), mat, n, 1, false));
    }
    for (uint32_t n : Ns) {
        std::vector<double> mat;
        const bool brute = n <= 256;
        fill_random(mat, n, 2, seed);
        add(audit("M2-random-N" + std::to_string(n), mat, n, 2, brute));
        fill_all_equal(mat, n, 2);
        add(audit("M2-all-equal-N" + std::to_string(n), mat, n, 2, brute));
        fill_strict_inc_x(mat, n, 2, seed);
        add(audit("M2-sorted-x-rand-y-N" + std::to_string(n), mat, n, 2, brute));
        fill_reversed_x(mat, n, 2, seed);
        add(audit("M2-reversed-x-N" + std::to_string(n), mat, n, 2, brute));
        fill_few_unique_y(mat, n, 2, seed);
        add(audit("M2-few-unique-y-N" + std::to_string(n), mat, n, 2, brute));
    }
    {
        const uint32_t adv_ns[] = {64, 1000, 2048, 4095};
        for (uint32_t n : adv_ns) {
            std::vector<double> mat;
            fill_strict_inc_x(mat, n, 2, seed);
            add(audit("M2-sortedness-1-N" + std::to_string(n), mat, n, 2, n <= 256));
        }
    }
    std::cout << "diff summary rank_changes=" << total.rank_changes
              << " dom_changes=" << total.dom_changes
              << " front_changes=" << total.front_changes
              << " violations=" << total.violations << "\n";
    if (total.violations == 0 && total.brute_ok) {
        pass("every rank/dom/front change traces to an equal-x unequal-y row (or a row it dominates)");
    }

    std::cout << "=== 2. checker dispatches on the rule id ===\n";
    {
        const std::vector<double> mat = {0, 5, 0, 1};
        const std::vector<uint32_t> new_front = {1};
        const std::vector<uint32_t> new_drop = {0};
        const std::vector<uint32_t> new_wit = {1};
        const std::vector<uint32_t> old_front = {0, 1};
        auto acc_new = gyro_check::check_front(mat.data(), 2, 2, new_front.data(), 1, new_drop.data(),
                                               new_wit.data(), 1, gyro_check::kRuleWeakDominanceLower);
        auto rej_v1 = gyro_check::check_front(mat.data(), 2, 2, new_front.data(), 1, new_drop.data(),
                                              new_wit.data(), 1, gyro_check::kRuleGyroCodeV1);
        auto acc_v1 = gyro_check::check_front(mat.data(), 2, 2, old_front.data(), 2, nullptr, nullptr, 0,
                                              gyro_check::kRuleGyroCodeV1);
        auto rej_new = gyro_check::check_front(mat.data(), 2, 2, old_front.data(), 2, nullptr, nullptr, 0,
                                               gyro_check::kRuleWeakDominanceLower);
        std::cout << "checker weak_dominance_lower on same-x witness: "
                  << (acc_new.accept ? "accept" : "reject: " + acc_new.reason) << "\n";
        std::cout << "checker gyro_code_v1 on that certificate: "
                  << (rej_v1.accept ? "accept" : "reject: " + rej_v1.reason) << "\n";
        std::cout << "checker gyro_code_v1 on both-on-front: "
                  << (acc_v1.accept ? "accept" : "reject: " + acc_v1.reason) << "\n";
        std::cout << "checker weak_dominance_lower on that certificate: "
                  << (rej_new.accept ? "accept" : "reject: " + rej_new.reason) << "\n";
        if (!acc_new.accept) fail("new rule rejected its own same-x witness");
        if (rej_v1.accept || rej_v1.reason.find("does not dominate") == std::string::npos)
            fail("gyro_code_v1 did not reject the same-x witness");
        if (!acc_v1.accept) fail("gyro_code_v1 rejected the legacy both-on-front certificate");
        if (rej_new.accept || rej_new.reason.find("is dominated") == std::string::npos)
            fail("weak_dominance_lower did not reject the legacy both-on-front certificate");
        else pass("each rule accepts its certificate and rejects the other");
    }

    std::cout << "=== 3. PrymGyroSort parity under weak_dominance_lower ===\n";
    check_published("identical_xy", {1, 1, 1, 1}, {1, 1});
    check_published("same_x_better_y", {-0.78, -2.657, -0.78, -2.548}, {1, 2});
    check_published("smaller_x_equal_y", {0, 0, 1, 0}, {1, 2});

    {
        std::ifstream in(PRYM_BOOK_CSV);
        if (!in) {
            fail(std::string("cannot read ") + PRYM_BOOK_CSV);
        } else {
            std::string line;
            std::getline(in, line);
            std::vector<double> mat;
            std::vector<std::string> ids;
            while (std::getline(in, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line);
                std::string id, risk, cost, label;
                if (!std::getline(ss, id, ',') || !std::getline(ss, risk, ',') || !std::getline(ss, cost, ',')) {
                    fail("bad book row");
                    break;
                }
                ids.push_back(id);
                mat.push_back(std::stod(risk));
                mat.push_back(std::stod(cost));
            }
            const uint32_t n = static_cast<uint32_t>(ids.size());
            std::vector<int32_t> ranks(n), legacy(n);
            gyro::exact_rank_2d_fenwick(mat.data(), n, 2, ranks.data(), nullptr,
                                        DominanceRule::WeakDominanceLower);
            gyro::exact_rank_2d_fenwick(mat.data(), n, 2, legacy.data(), nullptr,
                                        DominanceRule::GyroCodeV1);
            const std::string hash = ranks_sha256(ranks);
            const char* published = "968b5b2b85e9c402664f05a44b240ae657b70a57d56ef59e392cd567b12e0121";
            const bool hash_ok = hash == published;
            std::cout << "prym book.csv n=" << n << " identity_sha256 " << (hash_ok ? "MATCH" : "DIFFER")
                      << " " << hash << "\n";
            if (!hash_ok) fail("book identity hash differs from PrymGyroSort test_weak_dominance_ties.py");

            const bool legacy_same = legacy == ranks;
            std::cout << "prym book.csv legacy gyro_code_v1 ranks "
                      << (legacy_same ? "also match (their note: this file's layers do not move on the tie bug)"
                                      : "DIFFER from weak_dominance_lower")
                      << "\n";

            std::vector<int32_t> brute;
            brute_layers(mat, n, 2, brute);
            if (brute != ranks) fail("book fenwick ranks differ from the O(n^2) layer oracle");
            else pass("book ranks match the O(n^2) symmetric layer oracle");

            const char* front_ids[] = {"B0000", "B0004", "B0006", "B0056", "B0113", "B0170", "B0227"};
            std::vector<std::string> got_front;
            for (uint32_t i = 0; i < n; ++i)
                if (ranks[i] == 1) got_front.push_back(ids[i]);
            bool front_ok = got_front.size() == 7;
            if (front_ok) {
                for (int k = 0; k < 7; ++k)
                    if (got_front[static_cast<size_t>(k)] != front_ids[k]) front_ok = false;
            }
            std::cout << "prym book front (" << got_front.size() << "):";
            for (const auto& id : got_front) std::cout << " " << id;
            std::cout << (front_ok ? " MATCH published front.csv\n" : " DIFFER published front.csv\n");
            if (!front_ok) fail("book front ids differ from artifacts/golden/book/front.csv");
            else pass("book front matches PrymGyroSort's published front");
        }
    }

    if (g_failures) {
        std::cout << "acceptance failures: " << g_failures << "\n";
        return 1;
    }
    std::cout << "acceptance checks passed\n";
    return 0;
}
