/**
 * Emit a weak_dominance_lower front certificate for a points file.
 *
 *   emit_front_cert points.txt cert.txt
 *
 * Ranks are computed with the certificate pointer set. Omitting that pointer
 * in other callers leaves rank output unchanged. Exit 0 on success, 1 if the
 * ranker produced no certificate (m == 0 and n > 0), 2 on usage or I/O.
 *
 * Build:
 *   g++ -O2 -std=c++17 -Iinclude tools/emit_front_cert.cpp -o emit_front_cert
 */

#include "gyro_rank.hpp"
#include "gyro_front_check.hpp"

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: emit_front_cert points.txt cert.txt\n";
        return 2;
    }
    std::ifstream in(argv[1]);
    if (!in) {
        std::cerr << "cannot read points file\n";
        return 2;
    }
    gyro_check::PointTable table;
    gyro_check::IoStatus pts = gyro_check::read_points(in, table);
    if (!pts.ok) {
        std::cerr << pts.reason << "\n";
        return 2;
    }

    std::vector<int32_t> ranks(table.n, 0);
    std::vector<int32_t> dom(table.n, 0);
    gyro::FrontCertificate cert;
    const double* data = table.matrix.empty() ? nullptr : table.matrix.data();
    int32_t* ranks_ptr = ranks.empty() ? nullptr : ranks.data();
    int32_t* dom_ptr = dom.empty() ? nullptr : dom.data();
    gyro::execute_gyro_rank(data, table.n, table.m, ranks_ptr, dom_ptr, false, &cert);
    if (!cert.produced || cert.witness.size() != cert.dropped.size()) {
        std::cerr << "no certificate (m == 0 is a ranker no-op)\n";
        return 1;
    }

    std::ofstream out(argv[2]);
    if (!out) {
        std::cerr << "cannot write certificate file\n";
        return 2;
    }
    if (!gyro_check::write_certificate(out, cert.n, cert.m, cert.front, cert.dropped, cert.witness,
                                      gyro::dominance_rule_id(cert.rule))) {
        std::cerr << "cannot write certificate file\n";
        return 2;
    }
    std::cout << "front " << cert.front.size() << " dropped " << cert.dropped.size() << "\n";
    return 0;
}
