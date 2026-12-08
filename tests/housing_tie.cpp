/**
 * Capped California housing, first 10000 finite rows.
 *
 * Built once from the public file named in PrymGyroSort docs/stranger/SOURCE.md
 * (ageron/handson-ml housing.csv). Keep median_income and median_house_value,
 * drop non-finite rows (none), keep the first 10000 in source order, keep the
 * published caps (income 15.0001, value 500001). The bytes are that rebuild:
 * sha256 46ebf512a8b6f169ff3de79dd51fafd33b27d6152a9cfed6297d0324d8418216.
 * Row i is id H%05d. Both columns are higher-is-better, so the kernel sees
 * the negated pair. Not generated at test time.
 *
 * weak_dominance_lower front is 31 rows. gyro_code_v1 front is those 31 plus
 * H01566, the equal-income / lower-value row that identical-(x, y) batching
 * drops off rank 1.
 *
 * Build:
 *   g++ -O2 -std=c++17 -Wall -Wextra -Iinclude tests/housing_tie.cpp -o housing_tie \
 *       -DHOUSING_CSV=\"tests/fixtures/housing_10k_capped.csv\"
 */

#include "gyro_rank.hpp"
#include "gyro_front_check.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static int g_failures = 0;

static void fail(const std::string& msg) {
    ++g_failures;
    std::cout << "FAIL " << msg << "\n";
}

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
            hh = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
        }
        h[0] += a; h[1] += b; h[2] += c; h[3] += d; h[4] += e; h[5] += f; h[6] += g; h[7] += hh;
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

static std::string id_of(uint32_t i) {
    char buf[16];
    std::snprintf(buf, sizeof(buf), "H%05u", i);
    return buf;
}

// Rank-1 rows under weak_dominance_lower, file order.
static const uint32_t kWeakFront[] = {
    4352, 4604, 4605, 4606, 4626, 4678, 5242, 5247, 5248, 5257, 5275, 5281, 5291,
    6391, 6399, 6590, 6591, 6592, 6727, 6736, 8805, 8846, 8847, 8848, 8849, 8850,
    8851, 8852, 8853, 8854, 8878};
static constexpr uint32_t kV1Only = 1566; // H01566

int main() {
    std::ifstream in(HOUSING_CSV, std::ios::binary);
    if (!in) {
        fail(std::string("cannot read ") + HOUSING_CSV);
        return 1;
    }
    std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const char* file_sha = "46ebf512a8b6f169ff3de79dd51fafd33b27d6152a9cfed6297d0324d8418216";
    const std::string got_file = sha256_hex(reinterpret_cast<const uint8_t*>(bytes.data()), bytes.size());
    if (got_file != file_sha) fail("housing csv sha256 " + got_file);
    else std::cout << "file sha256 MATCH " << got_file << "\n";

    std::stringstream ss(bytes);
    std::string line;
    if (!std::getline(ss, line)) fail("missing header");
    std::vector<double> mat;
    while (std::getline(ss, line)) {
        if (line.empty()) continue;
        const auto comma = line.find(',');
        if (comma == std::string::npos) {
            fail("bad row");
            break;
        }
        const double income = std::stod(line.substr(0, comma));
        const double value = std::stod(line.substr(comma + 1));
        mat.push_back(-income);
        mat.push_back(-value);
    }
    const uint32_t n = static_cast<uint32_t>(mat.size() / 2);
    if (n != 10000) fail("expected 10000 rows, got " + std::to_string(n));

    std::vector<int32_t> weak_ranks(n), v1_ranks(n), dom(n);
    gyro::FrontCertificate cert;
    gyro::execute_gyro_rank(mat.data(), n, 2, weak_ranks.data(), dom.data(), false, &cert,
                            gyro::DominanceRule::WeakDominanceLower);
    gyro::execute_gyro_rank(mat.data(), n, 2, v1_ranks.data(), nullptr, false, nullptr,
                            gyro::DominanceRule::GyroCodeV1);

    const char* weak_hash = "22cc811f06d78cf00792d4ccf941e96a09cd62b26170d9e58a93bcbc722fa67a";
    const std::string hash = ranks_sha256(weak_ranks);
    if (hash != weak_hash) fail("weak identity " + hash);
    else std::cout << "weak_dominance_lower identity_sha256 MATCH " << hash << "\n";

    std::vector<uint32_t> weak_front, v1_front;
    for (uint32_t i = 0; i < n; ++i) {
        if (weak_ranks[i] == 1) weak_front.push_back(i);
        if (v1_ranks[i] == 1) v1_front.push_back(i);
    }
    const std::vector<uint32_t> expect_weak(std::begin(kWeakFront), std::end(kWeakFront));
    if (weak_front != expect_weak || cert.front != expect_weak) {
        fail("weak front size " + std::to_string(weak_front.size()));
    } else {
        std::cout << "weak front " << weak_front.size() << ":";
        for (uint32_t id : weak_front) std::cout << " " << id_of(id);
        std::cout << "\n";
    }

    std::vector<uint32_t> expect_v1 = expect_weak;
    expect_v1.push_back(kV1Only);
    std::sort(expect_v1.begin(), expect_v1.end());
    if (v1_front != expect_v1) {
        fail("v1 front size " + std::to_string(v1_front.size()));
    } else {
        std::cout << "gyro_code_v1 front " << v1_front.size()
                  << " differs by " << id_of(kV1Only) << " only\n";
    }
    if (!(weak_ranks[kV1Only] > 1 && v1_ranks[kV1Only] == 1)) {
        fail(id_of(kV1Only) + " is not rank 1 only under gyro_code_v1");
    }

    auto accepted = gyro_check::check_front(
        mat.data(), n, 2, cert.front.data(), static_cast<uint32_t>(cert.front.size()),
        cert.dropped.data(), cert.witness.data(), static_cast<uint32_t>(cert.dropped.size()),
        gyro_check::kRuleWeakDominanceLower);
    auto rejected = gyro_check::check_front(
        mat.data(), n, 2, cert.front.data(), static_cast<uint32_t>(cert.front.size()),
        cert.dropped.data(), cert.witness.data(), static_cast<uint32_t>(cert.dropped.size()),
        gyro_check::kRuleGyroCodeV1);
    std::cout << "check_front weak_dominance_lower: " << (accepted.accept ? "accept" : "reject: " + accepted.reason)
              << "\n";
    std::cout << "check_front gyro_code_v1 on that certificate: "
              << (rejected.accept ? "accept" : "reject: " + rejected.reason) << "\n";
    if (!accepted.accept) fail("checker rejected the weak certificate");
    if (rejected.accept || rejected.reason.find("does not dominate") == std::string::npos) {
        fail("gyro_code_v1 did not reject the weak certificate for a same-x witness");
    }

    if (g_failures) {
        std::cout << "housing tie failures: " << g_failures << "\n";
        return 1;
    }
    std::cout << "housing front tie passed\n";
    return 0;
}
