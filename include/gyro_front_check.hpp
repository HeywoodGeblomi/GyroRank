// Copyright (c) 2026 Heywood Geblomi
// SPDX-License-Identifier: MIT

/**
 * @file gyro_front_check.hpp
 * @brief Independent checker for a GyroRank undominated-front certificate.
 *
 * Does not include gyro_rank.hpp and does not recompute layer ranks.
 * check_front dispatches on the dominance rule id.
 *
 * weak_dominance_lower (default, shared with PrymGyroSort's symmetric rule):
 *   M >= 2: q dominates p iff q.x <= p.x && q.y <= p.y && (q.x < p.x || q.y < p.y)
 *   The front sweep sorts by (x, y) and folds y into the running minimum
 *   only after an identical (x, y) group has been tested. Same x with a
 *   strictly smaller y therefore dominates.
 * gyro_code_v1 (legacy equal-x batch):
 *   M >= 2: q dominates p iff q.x < p.x && q.y <= p.y
 *   The front sweep sorts by x and folds y only after the whole equal-x
 *   group has been tested. Same x does not dominate.
 * Both, M == 1: q dominates p iff q.x < p.x (column 0).
 * Identical rows do not dominate each other. Later columns are ignored.
 * Comparisons are exact IEEE ==, <, and <=, including ±Inf. NaN is rejected.
 *
 * Complexity of check_front, n points:
 *   - partition and witness predicates: O(n)
 *   - undominated-front half: O(n log n) for M >= 2, O(n) for M == 1
 * The sweep is a direct check of the selected predicate, not a Fenwick
 * layer ranking and not the O(n^2) oracle used in tests.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ios>
#include <istream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace gyro_check {

inline constexpr const char* kCertMagic = "gyro_front_cert";
inline constexpr int kCertVersion = 1;
inline constexpr const char* kRuleWeakDominanceLower = "weak_dominance_lower";
inline constexpr const char* kRuleGyroCodeV1 = "gyro_code_v1";
// Default rule written by emitters. gyro_code_v1 stays a distinct legacy id.
inline constexpr const char* kDominanceRule = kRuleWeakDominanceLower;

struct CheckResult {
    bool accept = false;
    std::string reason;
};

struct ParsedCertificate {
    uint32_t n = 0;
    uint32_t m = 0;
    std::string rule;
    std::vector<uint32_t> front;
    std::vector<uint32_t> dropped;
    std::vector<uint32_t> witness;
};

struct ParseOutcome {
    bool ok = false;
    std::string reason;
    ParsedCertificate cert;
};

struct PointTable {
    uint32_t n = 0;
    uint32_t m = 0;
    std::vector<double> matrix; // row-major, n * m
};

struct IoStatus {
    bool ok = false;
    std::string reason;
};

inline CheckResult accept_result() {
    CheckResult r;
    r.accept = true;
    return r;
}

inline CheckResult reject_result(std::string reason) {
    CheckResult r;
    r.accept = false;
    r.reason = std::move(reason);
    return r;
}

inline bool rule_is_known(const char* rule) {
    return rule != nullptr &&
           (std::strcmp(rule, kRuleWeakDominanceLower) == 0 ||
            std::strcmp(rule, kRuleGyroCodeV1) == 0);
}

inline bool rule_is_gyro_code_v1(const char* rule) {
    return rule != nullptr && std::strcmp(rule, kRuleGyroCodeV1) == 0;
}

inline bool dominates_rule(const char* rule, const double* matrix, uint32_t m,
                           uint32_t q, uint32_t p) {
    if (m <= 1) {
        return matrix[static_cast<size_t>(q) * m] < matrix[static_cast<size_t>(p) * m];
    }
    const double qx = matrix[static_cast<size_t>(q) * m + 0];
    const double qy = matrix[static_cast<size_t>(q) * m + 1];
    const double px = matrix[static_cast<size_t>(p) * m + 0];
    const double py = matrix[static_cast<size_t>(p) * m + 1];
    if (rule_is_gyro_code_v1(rule)) return qx < px && qy <= py;
    return qx <= px && qy <= py && (qx < px || qy < py);
}

/**
 * Confirm a claimed front.
 *
 * front / dropped / witness use original row indices. witness has one entry
 * per dropped row (dropped_n is the length of both arrays).
 * matrix is row-major with stride m. n == 0 accepts an empty partition.
 */
inline CheckResult check_front(const double* matrix,
                               uint32_t n,
                               uint32_t m,
                               const uint32_t* front,
                               uint32_t front_n,
                               const uint32_t* dropped,
                               const uint32_t* witness,
                               uint32_t dropped_n,
                               const char* rule_id = kRuleWeakDominanceLower) {
    if (!rule_is_known(rule_id)) return reject_result("dominance rule is not recognized");
    if (n == 0) {
        const uint64_t cover0 =
            static_cast<uint64_t>(front_n) + static_cast<uint64_t>(dropped_n);
        if (cover0 == 0) return accept_result();
        return reject_result("partition: cover size " + std::to_string(cover0) +
                             " does not equal n 0");
    }
    if (m == 0) return reject_result("input: m is 0");

    const uint32_t cols = (m <= 1) ? 1u : 2u;
    for (uint32_t i = 0; i < n; ++i) {
        for (uint32_t c = 0; c < cols; ++c) {
            double v = matrix[static_cast<size_t>(i) * m + c];
            if (std::isnan(v)) {
                return reject_result("input: NaN coordinate at point " + std::to_string(i));
            }
        }
    }

    const uint64_t cover = static_cast<uint64_t>(front_n) + static_cast<uint64_t>(dropped_n);
    if (cover != static_cast<uint64_t>(n)) {
        return reject_result("partition: cover size " + std::to_string(cover) +
                             " does not equal n " + std::to_string(n));
    }

    std::vector<uint8_t> seen(n, 0);
    auto claim = [&](uint32_t id, const char* kind) -> CheckResult {
        if (id >= n) {
            return reject_result(std::string("partition: ") + kind + " index out of range");
        }
        if (seen[id]) {
            return reject_result("partition: duplicate index " + std::to_string(id));
        }
        seen[id] = 1;
        return accept_result();
    };
    for (uint32_t i = 0; i < front_n; ++i) {
        CheckResult step = claim(front[i], "front");
        if (!step.accept) return step;
    }
    for (uint32_t i = 0; i < dropped_n; ++i) {
        CheckResult step = claim(dropped[i], "dropped");
        if (!step.accept) return step;
    }
    for (uint32_t id = 0; id < n; ++id) {
        if (!seen[id]) {
            return reject_result("partition: missing index " + std::to_string(id));
        }
    }

    for (uint32_t i = 0; i < dropped_n; ++i) {
        uint32_t d = dropped[i];
        uint32_t w = witness[i];
        if (w >= n) {
            return reject_result("witness: index out of range for dropped point " +
                                 std::to_string(d));
        }
        if (!dominates_rule(rule_id, matrix, m, w, d)) {
            return reject_result("witness: " + std::to_string(w) + " does not dominate " +
                                 std::to_string(d));
        }
    }

    std::vector<uint8_t> is_front(n, 0);
    for (uint32_t i = 0; i < front_n; ++i) is_front[front[i]] = 1;

    if (m <= 1) {
        // Direct O(n) check: a row is undominated iff its value equals the minimum.
        double min_v = matrix[0];
        for (uint32_t i = 1; i < n; ++i) {
            double v = matrix[static_cast<size_t>(i) * m];
            if (v < min_v) min_v = v;
        }
        for (uint32_t i = 0; i < front_n; ++i) {
            uint32_t id = front[i];
            if (!(matrix[static_cast<size_t>(id) * m] == min_v)) {
                return reject_result("front: point " + std::to_string(id) + " is dominated");
            }
        }
        return accept_result();
    }

    // Direct O(n log n) check. gyro_code_v1 sorts by x and defers the running
    // minimum until the equal-x group is finished. weak_dominance_lower sorts
    // by (x, y) and defers it until the identical (x, y) group is finished.
    const bool legacy = rule_is_gyro_code_v1(rule_id);
    std::vector<uint32_t> order(n);
    for (uint32_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        const double ax = matrix[static_cast<size_t>(a) * m];
        const double bx = matrix[static_cast<size_t>(b) * m];
        if (ax != bx) return ax < bx;
        if (!legacy) {
            const double ay = matrix[static_cast<size_t>(a) * m + 1];
            const double by = matrix[static_cast<size_t>(b) * m + 1];
            if (ay != by) return ay < by;
        }
        return a < b;
    });

    bool seen_prev = false;
    double min_y = 0.0;
    uint32_t i = 0;
    while (i < n) {
        uint32_t j = i + 1;
        const double x0 = matrix[static_cast<size_t>(order[i]) * m];
        const double y0 = matrix[static_cast<size_t>(order[i]) * m + 1];
        if (legacy) {
            while (j < n && matrix[static_cast<size_t>(order[j]) * m] == x0) ++j;
        } else {
            while (j < n
                   && matrix[static_cast<size_t>(order[j]) * m] == x0
                   && matrix[static_cast<size_t>(order[j]) * m + 1] == y0) ++j;
        }
        if (seen_prev) {
            for (uint32_t k = i; k < j; ++k) {
                uint32_t idx = order[k];
                double y = matrix[static_cast<size_t>(idx) * m + 1];
                if (is_front[idx] && min_y <= y) {
                    return reject_result("front: point " + std::to_string(idx) + " is dominated");
                }
            }
        }
        for (uint32_t k = i; k < j; ++k) {
            double y = matrix[static_cast<size_t>(order[k]) * m + 1];
            if (!seen_prev || y < min_y) min_y = y;
            seen_prev = true;
        }
        i = j;
    }
    return accept_result();
}

inline CheckResult check_table(const PointTable& table, const ParsedCertificate& cert) {
    if (table.n != cert.n) return reject_result("certificate n does not match points");
    if (table.m != cert.m) return reject_result("certificate m does not match points");
    if (cert.dropped.size() != cert.witness.size()) {
        return reject_result("witness: count does not match dropped");
    }
    return check_front(table.matrix.empty() ? nullptr : table.matrix.data(),
                       table.n,
                       table.m,
                       cert.front.empty() ? nullptr : cert.front.data(),
                       static_cast<uint32_t>(cert.front.size()),
                       cert.dropped.empty() ? nullptr : cert.dropped.data(),
                       cert.witness.empty() ? nullptr : cert.witness.data(),
                       static_cast<uint32_t>(cert.dropped.size()),
                       cert.rule.c_str());
}

inline bool write_certificate(std::ostream& out,
                              uint32_t n,
                              uint32_t m,
                              const std::vector<uint32_t>& front,
                              const std::vector<uint32_t>& dropped,
                              const std::vector<uint32_t>& witness,
                              const char* rule = kRuleWeakDominanceLower) {
    if (dropped.size() != witness.size()) return false;
    if (!rule_is_known(rule)) return false;
    out << kCertMagic << ' ' << kCertVersion << '\n';
    out << "dominance " << rule << '\n';
    out << "n " << n << '\n';
    out << "m " << m << '\n';
    out << "front " << front.size();
    for (uint32_t id : front) out << ' ' << id;
    out << '\n';
    out << "dropped " << dropped.size() << '\n';
    for (size_t i = 0; i < dropped.size(); ++i) {
        out << dropped[i] << ' ' << witness[i] << '\n';
    }
    return static_cast<bool>(out);
}

inline ParseOutcome parse_certificate(std::istream& in) {
    ParseOutcome out;
    std::string tok;
    auto need_kw = [&](const char* kw) -> bool {
        if (!(in >> tok) || tok != kw) {
            out.reason = std::string("bad certificate format: expected ") + kw;
            return false;
        }
        return true;
    };
    auto need_u32 = [&](uint32_t& slot, const char* what) -> bool {
        unsigned long long v = 0;
        if (!(in >> v)) {
            out.reason = std::string("bad certificate format: expected ") + what;
            return false;
        }
        if (v > 0xffffffffull) {
            out.reason = std::string("bad certificate format: ") + what + " out of range";
            return false;
        }
        slot = static_cast<uint32_t>(v);
        return true;
    };

    if (!need_kw(kCertMagic)) return out;
    uint32_t version = 0;
    if (!need_u32(version, "version")) return out;
    if (version != static_cast<uint32_t>(kCertVersion)) {
        out.reason = "bad certificate format: unsupported version";
        return out;
    }
    if (!need_kw("dominance")) return out;
    if (!(in >> tok) || !rule_is_known(tok.c_str())) {
        out.reason = "bad certificate format: dominance rule is not weak_dominance_lower or gyro_code_v1";
        return out;
    }
    out.cert.rule = tok;
    if (!need_kw("n")) return out;
    if (!need_u32(out.cert.n, "n")) return out;
    if (!need_kw("m")) return out;
    if (!need_u32(out.cert.m, "m")) return out;
    if (!need_kw("front")) return out;
    uint32_t n_front = 0;
    if (!need_u32(n_front, "front count")) return out;
    out.cert.front.resize(n_front);
    for (uint32_t i = 0; i < n_front; ++i) {
        if (!need_u32(out.cert.front[i], "front id")) return out;
    }
    if (!need_kw("dropped")) return out;
    uint32_t n_dropped = 0;
    if (!need_u32(n_dropped, "dropped count")) return out;
    out.cert.dropped.resize(n_dropped);
    out.cert.witness.resize(n_dropped);
    for (uint32_t i = 0; i < n_dropped; ++i) {
        if (!need_u32(out.cert.dropped[i], "dropped id")) return out;
        if (!need_u32(out.cert.witness[i], "witness id")) return out;
    }
    in >> std::ws;
    if (in.peek() != std::char_traits<char>::eof()) {
        out.reason = "bad certificate format: trailing data";
        return out;
    }
    out.ok = true;
    return out;
}

inline IoStatus read_points(std::istream& in, PointTable& table) {
    IoStatus st;
    unsigned long long n = 0;
    unsigned long long m = 0;
    if (!(in >> n >> m)) {
        st.reason = "bad points: expected n m";
        return st;
    }
    if (n > 0xffffffffull || m > 0xffffffffull) {
        st.reason = "bad points: n or m out of range";
        return st;
    }
    if (m != 0 && n > (0xffffffffull / m)) {
        st.reason = "bad points: n*m overflows";
        return st;
    }
    table.n = static_cast<uint32_t>(n);
    table.m = static_cast<uint32_t>(m);
    const size_t need = static_cast<size_t>(table.n) * static_cast<size_t>(table.m);
    table.matrix.assign(need, 0.0);
    for (size_t i = 0; i < need; ++i) {
        if (!(in >> table.matrix[i])) {
            st.reason = "bad points: not enough values";
            return st;
        }
    }
    in >> std::ws;
    if (in.peek() != std::char_traits<char>::eof()) {
        st.reason = "bad points: trailing data";
        return st;
    }
    st.ok = true;
    return st;
}

} // namespace gyro_check
