/**
 * Opt-in front certificate and the independent checker.
 *
 * Build:
 *   g++ -O2 -std=c++17 -Wall -Wextra -Iinclude tests/front_cert.cpp -o front_cert_test
 *
 * The brute-force oracle below is the spec of gyro_code_v1. There is no
 * property-test framework in this repo; the harness samples fixed edges and
 * random matrices against that oracle.
 *
 * Tie locked here, matching exact_rank_2d_fenwick (equal-x batch, inclusive
 * y prefix) rather than the symmetric formula in docs/GYR-AXX-001-Track1.md
 * and rather than PrymGyroSort's identical-(x, y) batch:
 *   same x, strictly smaller y  -> does NOT dominate
 *   smaller x, equal y          -> dominates
 */

#include "gyro_rank.hpp"
#include "gyro_front_check.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using gyro::FrontCertificate;

static int g_failures = 0;
static int g_tests = 0;

static void report(const std::string& name, bool ok, const std::string& detail = "") {
    ++g_tests;
    if (ok) {
        std::cout << "[PASS] " << name << "\n";
    } else {
        ++g_failures;
        std::cout << "[FAIL] " << name;
        if (!detail.empty()) std::cout << " — " << detail;
        std::cout << "\n";
    }
}

static const double* data_of(const std::vector<double>& mat) {
    return mat.empty() ? nullptr : mat.data();
}

struct Ranked {
    std::vector<int32_t> ranks;
    std::vector<int32_t> dom;
    FrontCertificate cert;
    bool with_cert = false;
};

static Ranked run_rank(const std::vector<double>& mat, uint32_t n, uint32_t m, bool with_cert) {
    Ranked r;
    r.with_cert = with_cert;
    r.ranks.assign(n, 7);
    r.dom.assign(n, 7);
    r.cert.front = {99};
    r.cert.dropped = {99};
    r.cert.witness = {99};
    r.cert.produced = true;
    r.cert.n = 12345;
    int32_t* ranks = r.ranks.empty() ? nullptr : r.ranks.data();
    int32_t* dom = r.dom.empty() ? nullptr : r.dom.data();
    if (with_cert) {
        gyro::execute_gyro_rank(data_of(mat), n, m, ranks, dom, false, &r.cert);
    } else {
        gyro::execute_gyro_rank(data_of(mat), n, m, ranks, dom, false);
    }
    return r;
}

static bool vec_eq(const std::vector<int32_t>& a, const std::vector<int32_t>& b) {
    return a == b;
}

static gyro_check::CheckResult check_cert(const std::vector<double>& mat,
                                          uint32_t n,
                                          uint32_t m,
                                          const std::vector<uint32_t>& front,
                                          const std::vector<uint32_t>& dropped,
                                          const std::vector<uint32_t>& witness) {
    return gyro_check::check_front(data_of(mat),
                                   n,
                                   m,
                                   front.empty() ? nullptr : front.data(),
                                   static_cast<uint32_t>(front.size()),
                                   dropped.empty() ? nullptr : dropped.data(),
                                   witness.empty() ? nullptr : witness.data(),
                                   static_cast<uint32_t>(dropped.size()));
}

static bool oracle_dominates(const std::vector<double>& mat, uint32_t m, uint32_t q, uint32_t p) {
    if (q == p) return false;
    if (m <= 1) return mat[static_cast<size_t>(q) * m] < mat[static_cast<size_t>(p) * m];
    const double qx = mat[static_cast<size_t>(q) * m + 0];
    const double qy = mat[static_cast<size_t>(q) * m + 1];
    const double px = mat[static_cast<size_t>(p) * m + 0];
    const double py = mat[static_cast<size_t>(p) * m + 1];
    return qx < px && qy <= py;
}

static bool ids_partition(uint32_t n,
                          const std::vector<uint32_t>& front,
                          const std::vector<uint32_t>& dropped) {
    if (front.size() + dropped.size() != n) return false;
    std::vector<int> seen(n, 0);
    for (uint32_t id : front) {
        if (id >= n || seen[id]) return false;
        seen[id] = 1;
    }
    for (uint32_t id : dropped) {
        if (id >= n || seen[id]) return false;
        seen[id] = 1;
    }
    for (int s : seen)
        if (!s) return false;
    return true;
}

static std::string oracle_mismatch(const std::vector<double>& mat,
                                   uint32_t n,
                                   uint32_t m,
                                   const Ranked& ranked) {
    const FrontCertificate& c = ranked.cert;
    if (!c.produced) return "certificate not produced";
    if (c.n != n || c.m != m) return "n/m not recorded";
    if (c.witness.size() != c.dropped.size()) return "witness length";
    if (!std::is_sorted(c.front.begin(), c.front.end())) return "front not ascending";
    if (!std::is_sorted(c.dropped.begin(), c.dropped.end())) return "dropped not ascending";
    if (!ids_partition(n, c.front, c.dropped)) return "partition";

    std::vector<uint8_t> on(n, 0);
    for (uint32_t id : c.front) on[id] = 1;

    for (uint32_t p = 0; p < n; ++p) {
        bool any = false;
        uint32_t best = 0;
        for (uint32_t q = 0; q < n; ++q) {
            if (!oracle_dominates(mat, m, q, p)) continue;
            if (!any || q > best) {
                any = true;
                best = q;
            }
        }
        if (any == (on[p] != 0)) {
            return "front disagrees with brute at " + std::to_string(p);
        }
        if (n > 0 && m > 0 && (ranked.ranks[p] == 1) != (on[p] != 0)) {
            return "front disagrees with rank 1 at " + std::to_string(p);
        }
        if (!any) continue;
        bool found = false;
        for (size_t k = 0; k < c.dropped.size(); ++k) {
            if (c.dropped[k] != p) continue;
            found = true;
            if (c.witness[k] != best) {
                return "canonical witness at " + std::to_string(p) + " got " +
                       std::to_string(c.witness[k]) + " want " + std::to_string(best);
            }
        }
        if (!found) return "dominated point missing from dropped";
    }
    auto checked = check_cert(mat, n, m, c.front, c.dropped, c.witness);
    if (!checked.accept) return "checker rejected a brute-valid certificate: " + checked.reason;
    return "";
}

static void expect_matches_oracle(const std::string& name,
                                  const std::vector<double>& mat,
                                  uint32_t n,
                                  uint32_t m) {
    Ranked off = run_rank(mat, n, m, false);
    Ranked on = run_rank(mat, n, m, true);
    if (n == 0 || m == 0) {
        bool untouched = vec_eq(off.ranks, on.ranks) && vec_eq(off.dom, on.dom);
        std::string detail = oracle_mismatch(mat, n, m, on);
        if (m == 0 && n > 0) {
            report(name, untouched && !on.cert.produced && on.cert.front.empty(),
                   !untouched ? "ranks changed on the m=0 no-op" : detail);
            return;
        }
        report(name, untouched && detail.empty(), !untouched ? "off/on outputs differ" : detail);
        return;
    }
    bool same = vec_eq(off.ranks, on.ranks) && vec_eq(off.dom, on.dom);
    std::string detail = oracle_mismatch(mat, n, m, on);
    report(name, same && detail.empty(), !same ? "certificate mode changed ranks or dom" : detail);
}

static std::vector<double> row_major(std::initializer_list<std::initializer_list<double>> rows) {
    std::vector<double> mat;
    for (const auto& row : rows)
        mat.insert(mat.end(), row.begin(), row.end());
    return mat;
}

int main() {
    std::cout << "GyroRank front certificate\n";
    std::cout << "==========================\n";

    {
        std::vector<double> mat = row_major({{2, 2}, {0, 1}, {1, 1}, {0, 3}, {1, 0}});
        Ranked on = run_rank(mat, 5, 2, true);
        bool shape = on.cert.front == std::vector<uint32_t>({1, 3, 4}) &&
                     on.cert.dropped == std::vector<uint32_t>({0, 2}) &&
                     on.cert.witness == std::vector<uint32_t>({4, 1});
        report("hand_2d_canonical_witnesses", shape && on.cert.produced);
        expect_matches_oracle("hand_2d_oracle", mat, 5, 2);
    }

    {
        std::vector<double> mat = row_major({{0, 5}, {0, 1}});
        Ranked on = run_rank(mat, 2, 2, true);
        bool both = on.cert.front == std::vector<uint32_t>({0, 1}) && on.cert.dropped.empty();
        bool ranks = on.ranks[0] == 1 && on.ranks[1] == 1;
        auto good = check_cert(mat, 2, 2, on.cert.front, on.cert.dropped, on.cert.witness);
        report("equal_x_smaller_y_both_on_front", both && ranks && good.accept, good.reason);
        std::vector<uint32_t> front = {1};
        std::vector<uint32_t> dropped = {0};
        std::vector<uint32_t> witness = {1};
        auto bad = check_cert(mat, 2, 2, front, dropped, witness);
        report("equal_x_false_witness_rejected", !bad.accept && bad.reason.find("does not dominate") != std::string::npos,
               bad.reason);
    }

    {
        std::vector<double> mat = row_major({{0, 1}, {2, 1}});
        Ranked on = run_rank(mat, 2, 2, true);
        bool ok = on.cert.front == std::vector<uint32_t>({0}) &&
                  on.cert.dropped == std::vector<uint32_t>({1}) &&
                  on.cert.witness == std::vector<uint32_t>({0}) &&
                  on.ranks[0] == 1 && on.ranks[1] == 2;
        report("equal_y_smaller_x_dominates", ok);
    }

    {
        std::vector<double> mat = row_major({{1, 0}, {1, 1}, {1, 2}, {1, 3}, {1, 4}});
        Ranked on = run_rank(mat, 5, 2, true);
        report("equal_x_fan_all_on_front", on.cert.dropped.empty() && on.cert.front.size() == 5);
        std::vector<uint32_t> front = {0, 1, 2, 3};
        std::vector<uint32_t> dropped = {4};
        std::vector<uint32_t> witness = {0};
        auto bad = check_cert(mat, 5, 2, front, dropped, witness);
        report("equal_x_fan_tampered_witness_rejected",
               !bad.accept && bad.reason.find("does not dominate") != std::string::npos,
               bad.reason);
    }

    {
        std::vector<double> mat;
        for (int i = 0; i < 8; ++i) {
            mat.push_back(static_cast<double>(i));
            mat.push_back(static_cast<double>(100 - i));
        }
        expect_matches_oracle("antichain_all_on_front", mat, 8, 2);
        Ranked on = run_rank(mat, 8, 2, true);
        report("antichain_front_is_everyone", on.cert.front.size() == 8 && on.cert.dropped.empty());
    }

    {
        std::vector<double> mat = row_major({{1, 1}, {1, 1}, {1, 1}, {0, 0}});
        Ranked on = run_rank(mat, 4, 2, true);
        bool ok = on.cert.front == std::vector<uint32_t>({3}) &&
                  on.cert.dropped == std::vector<uint32_t>({0, 1, 2}) &&
                  on.cert.witness == std::vector<uint32_t>({3, 3, 3});
        report("duplicate_rows_share_witness", ok);
        expect_matches_oracle("duplicate_rows_oracle", mat, 4, 2);
    }

    {
        std::vector<double> mat(6, 0.25);
        expect_matches_oracle("all_equal_m2", mat, 3, 2);
        Ranked on = run_rank(mat, 3, 2, true);
        report("all_equal_m2_all_on_front", on.cert.front.size() == 3 && on.cert.dropped.empty());
    }

    {
        std::vector<double> mat = row_major({{0, 0}});
        expect_matches_oracle("single_point_m2", mat, 1, 2);
        Ranked on = run_rank(mat, 1, 2, true);
        report("single_point_m2_front", on.cert.front == std::vector<uint32_t>({0}) && on.cert.dropped.empty());
    }

    {
        std::vector<double> mat;
        expect_matches_oracle("empty_m2", mat, 0, 2);
        Ranked on = run_rank(mat, 0, 2, true);
        auto checked = check_cert(mat, 0, 2, on.cert.front, on.cert.dropped, on.cert.witness);
        report("empty_m2_accept", on.cert.produced && on.cert.front.empty() && checked.accept, checked.reason);
    }

    {
        std::vector<double> mat = {5, 3, 3, 4};
        Ranked on = run_rank(mat, 4, 1, true);
        bool shape = on.cert.front == std::vector<uint32_t>({1, 2}) &&
                     on.cert.dropped == std::vector<uint32_t>({0, 3}) &&
                     on.cert.witness == std::vector<uint32_t>({3, 2});
        bool dom_not_membership = on.dom[0] == 0 && on.ranks[0] > 1;
        report("m1_canonical_and_dom_out_is_not_membership", shape && dom_not_membership);
        expect_matches_oracle("m1_hand_oracle", mat, 4, 1);
    }

    {
        std::vector<double> mat = {2, 2, 2, 2};
        expect_matches_oracle("m1_all_equal", mat, 4, 1);
        Ranked on = run_rank(mat, 4, 1, true);
        report("m1_all_equal_all_on_front", on.cert.dropped.empty() && on.cert.front.size() == 4);
    }

    {
        std::vector<double> mat = {0.0};
        expect_matches_oracle("m1_single", mat, 1, 1);
    }

    {
        std::vector<double> mat;
        expect_matches_oracle("m1_empty", mat, 0, 1);
    }

    {
        std::vector<double> mat = {1, 2, 3};
        Ranked off = run_rank(mat, 3, 0, false);
        Ranked on = run_rank(mat, 3, 0, true);
        bool untouched = off.ranks == std::vector<int32_t>({7, 7, 7}) && on.ranks == off.ranks && on.dom == off.dom;
        report("m0_noop_no_certificate", untouched && !on.cert.produced && on.cert.n == 3 && on.cert.m == 0);
    }

    {
        std::vector<double> mat = {-0.0, 1.0, 0.0, 2.0};
        Ranked on = run_rank(mat, 2, 2, true);
        report("negative_zero_same_x_both_front",
               on.cert.front.size() == 2 && on.cert.dropped.empty() && on.ranks[0] == 1 && on.ranks[1] == 1);
        expect_matches_oracle("negative_zero_oracle", mat, 2, 2);
    }

    {
        const double inf = std::numeric_limits<double>::infinity();
        std::vector<double> mat = {0.0, 0.0, 1.0, inf, 0.0, inf, 1.0, 0.0};
        expect_matches_oracle("infinity_coordinates", mat, 4, 2);
    }

    {
        std::vector<double> mat = {0.0, 1.0, std::numeric_limits<double>::quiet_NaN(), 0.0};
        std::vector<uint32_t> front = {0, 1};
        auto bad = check_cert(mat, 2, 2, front, {}, {});
        report("nan_rejected", !bad.accept && bad.reason.find("NaN") != std::string::npos, bad.reason);
    }

    {
        std::vector<double> mat = row_major({{0, 1, 100}, {0, 1, -50}, {1, 1, 0}});
        Ranked on = run_rank(mat, 3, 3, true);
        bool shape = on.cert.front == std::vector<uint32_t>({0, 1}) &&
                     on.cert.dropped == std::vector<uint32_t>({2}) &&
                     on.cert.witness == std::vector<uint32_t>({1});
        report("third_column_ignored", shape);
        expect_matches_oracle("m3_oracle", mat, 3, 3);
    }

    {
        std::vector<double> mat = row_major({{0, 0}, {1, 1}, {2, 2}});
        Ranked on = run_rank(mat, 3, 2, true);
        report("chain_canonical_witness",
               on.cert.front == std::vector<uint32_t>({0}) &&
                   on.cert.dropped == std::vector<uint32_t>({1, 2}) &&
                   on.cert.witness == std::vector<uint32_t>({0, 1}));

        std::vector<uint32_t> front = on.cert.front;
        std::reverse(front.begin(), front.end());
        auto shuffled = check_cert(mat, 3, 2, front, on.cert.dropped, on.cert.witness);
        report("front_order_does_not_matter", shuffled.accept, shuffled.reason);

        std::vector<uint32_t> alt_w = {0, 0};
        auto alt = check_cert(mat, 3, 2, on.cert.front, on.cert.dropped, alt_w);
        report("noncanonical_witness_accepted", alt.accept, alt.reason);

        std::vector<uint32_t> bad_w = {2, 1};
        auto wrong = check_cert(mat, 3, 2, on.cert.front, on.cert.dropped, bad_w);
        report("wrong_witness_rejected", !wrong.accept && wrong.reason.find("does not dominate") != std::string::npos,
               wrong.reason);

        std::vector<uint32_t> self_w = {1, 1};
        auto self = check_cert(mat, 3, 2, on.cert.front, on.cert.dropped, self_w);
        report("self_witness_rejected", !self.accept && self.reason.find("does not dominate") != std::string::npos,
               self.reason);

        std::vector<uint32_t> oor = {99, 1};
        auto range = check_cert(mat, 3, 2, on.cert.front, on.cert.dropped, oor);
        report("witness_out_of_range_rejected", !range.accept && range.reason.find("out of range") != std::string::npos,
               range.reason);

        std::vector<uint32_t> slip_front = {0, 2};
        std::vector<uint32_t> slip_drop = {1};
        std::vector<uint32_t> slip_w = {0};
        auto slipped = check_cert(mat, 3, 2, slip_front, slip_drop, slip_w);
        report("dominated_point_on_front_rejected",
               !slipped.accept && slipped.reason.find("is dominated") != std::string::npos,
               slipped.reason);

        std::vector<uint32_t> miss_drop = {1};
        std::vector<uint32_t> miss_w = {0};
        auto missing = check_cert(mat, 3, 2, on.cert.front, miss_drop, miss_w);
        report("missing_point_rejected", !missing.accept && missing.reason.find("partition:") != std::string::npos,
               missing.reason);

        std::vector<uint32_t> dup_front = {0, 1};
        std::vector<uint32_t> dup_drop = {1};
        std::vector<uint32_t> dup_w = {0};
        auto dup = check_cert(mat, 3, 2, dup_front, dup_drop, dup_w);
        report("duplicate_id_rejected", !dup.accept && dup.reason.find("duplicate") != std::string::npos, dup.reason);
    }

    {
        std::vector<double> mat = row_major({{0, 0}, {1, 0}, {1, 2}, {3, 3}});
        Ranked on = run_rank(mat, 4, 2, true);
        Ranked press = run_rank(mat, 4, 2, true);
        int32_t* ranks = press.ranks.data();
        int32_t* dom = press.dom.data();
        FrontCertificate again;
        gyro::execute_gyro_rank(mat.data(), 4, 2, ranks, dom, true, &again);
        bool same = press.ranks == on.ranks && press.dom == on.dom && again.front == on.cert.front &&
                    again.dropped == on.cert.dropped && again.witness == on.cert.witness;
        report("memory_pressure_flag_does_not_change_cert", same);
        expect_matches_oracle("mixed_ties_oracle", mat, 4, 2);
    }

    {
        std::vector<double> mat = row_major({{0, 0}, {1, 1}, {2, 2}, {1, 0}});
        expect_matches_oracle("small_mixed_oracle", mat, 4, 2);
        Ranked on = run_rank(mat, 4, 2, true);
        std::stringstream ss;
        bool wrote = gyro_check::write_certificate(ss, on.cert.n, on.cert.m, on.cert.front, on.cert.dropped,
                                                   on.cert.witness);
        auto parsed = gyro_check::parse_certificate(ss);
        bool round = wrote && parsed.ok && parsed.cert.front == on.cert.front &&
                     parsed.cert.dropped == on.cert.dropped && parsed.cert.witness == on.cert.witness &&
                     parsed.cert.n == 4 && parsed.cert.m == 2;
        gyro_check::PointTable table;
        table.n = 4;
        table.m = 2;
        table.matrix = mat;
        auto checked = gyro_check::check_table(table, parsed.cert);
        report("text_round_trip_accept", round && checked.accept, checked.reason);

        if (!parsed.cert.witness.empty()) {
            parsed.cert.witness[0] = parsed.cert.dropped[0];
            std::stringstream bad_ss;
            gyro_check::write_certificate(bad_ss, parsed.cert.n, parsed.cert.m, parsed.cert.front, parsed.cert.dropped,
                                          parsed.cert.witness);
            auto reparsed = gyro_check::parse_certificate(bad_ss);
            auto rejected = gyro_check::check_table(table, reparsed.cert);
            report("text_tampered_witness_rejected",
                   reparsed.ok && !rejected.accept && rejected.reason.find("does not dominate") != std::string::npos,
                   rejected.reason);
        } else {
            report("text_tampered_witness_rejected", false, "fixture had an empty dropped set");
        }

        std::stringstream junk;
        junk << "gyro_front_cert 1\ndominance prym_equal_xy_batch\nn 1\nm 2\nfront 1 0\ndropped 0\n";
        auto foreign = gyro_check::parse_certificate(junk);
        report("foreign_dominance_rule_rejected", !foreign.ok && foreign.reason.find("gyro_code_v1") != std::string::npos,
               foreign.reason);

        parsed.cert.witness.pop_back();
        auto mismatch = gyro_check::check_table(table, parsed.cert);
        report("witness_count_mismatch_rejected",
               !mismatch.accept && mismatch.reason.find("count does not match") != std::string::npos,
               mismatch.reason);
    }

    {
        std::string detail;
        bool ok = true;
        uint32_t seed = 42;
        auto consider = [&](uint32_t n, uint32_t m, int mode, uint32_t seed_before) {
            if (!ok) return;
            std::vector<double> mat(static_cast<size_t>(n) * m);
            for (size_t i = 0; i < mat.size(); ++i) {
                if (mode == 0) mat[i] = gyro::lcg_uniform(seed);
                else mat[i] = static_cast<double>(static_cast<int>(gyro::lcg_next(seed) % 5) - 2);
            }
            Ranked off = run_rank(mat, n, m, false);
            Ranked on = run_rank(mat, n, m, true);
            if (off.ranks != on.ranks || off.dom != on.dom) {
                ok = false;
                detail = "ranks changed n=" + std::to_string(n) + " m=" + std::to_string(m) +
                         " seed=" + std::to_string(seed_before);
                return;
            }
            std::string mismatch = oracle_mismatch(mat, n, m, on);
            if (!mismatch.empty()) {
                ok = false;
                detail = mismatch + " n=" + std::to_string(n) + " m=" + std::to_string(m) +
                         " seed=" + std::to_string(seed_before);
                return;
            }
            if (on.cert.dropped.empty()) return;
            std::vector<uint32_t> front = on.cert.front;
            std::vector<uint32_t> dropped = on.cert.dropped;
            std::vector<uint32_t> witness = on.cert.witness;
            uint32_t moved = dropped.back();
            witness.pop_back();
            dropped.pop_back();
            front.push_back(moved);
            auto slipped = check_cert(mat, n, m, front, dropped, witness);
            if (slipped.accept || slipped.reason.find("is dominated") == std::string::npos) {
                ok = false;
                detail = "slipped front not rejected n=" + std::to_string(n) + " reason=" + slipped.reason;
            }
        };
        for (uint32_t n : {1u, 2u, 3u, 5u, 8u, 17u}) {
            for (uint32_t m : {1u, 2u, 4u}) {
                for (int mode = 0; mode < 2; ++mode) {
                    uint32_t seed_before = seed;
                    consider(n, m, mode, seed_before);
                }
            }
        }
        for (int rep = 0; rep < 40; ++rep) {
            uint32_t seed_before = seed;
            uint32_t n = 1u + (gyro::lcg_next(seed) % 24u);
            consider(n, 2, 1, seed_before);
        }
        consider(300, 2, 1, seed);
        report("property_oracle_and_slip", ok, detail);
    }

    std::cout << "==========================\n";
    std::cout << "Tests: " << g_tests << "   Failures: " << g_failures << "\n";
    if (g_failures > 0) {
        std::cout << "Front certificate checks failed.\n";
        return 1;
    }
    std::cout << "All front certificate checks passed.\n";
    return 0;
}
