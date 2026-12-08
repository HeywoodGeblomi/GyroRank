/**
 * Standalone checker for a GyroRank front certificate.
 *
 *   check_front points.txt cert.txt
 *
 * Prints "accept" or "reject: <reason>". Exit 0 on accept, 1 on reject,
 * 2 on usage or I/O failure.
 *
 * This program includes gyro_front_check.hpp only.
 *
 * points.txt:
 *   <n> <m>
 *   then n*m doubles, row-major
 *
 * Build:
 *   g++ -O2 -std=c++17 -Iinclude tools/check_front.cpp -o check_front
 */

#include "gyro_front_check.hpp"

#include <fstream>
#include <iostream>

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: check_front points.txt cert.txt\n";
        return 2;
    }
    std::ifstream points_in(argv[1]);
    if (!points_in) {
        std::cerr << "cannot read points file\n";
        return 2;
    }
    std::ifstream cert_in(argv[2]);
    if (!cert_in) {
        std::cerr << "cannot read certificate file\n";
        return 2;
    }

    gyro_check::PointTable table;
    gyro_check::IoStatus pts = gyro_check::read_points(points_in, table);
    if (!pts.ok) {
        std::cout << "reject: " << pts.reason << "\n";
        return 1;
    }
    gyro_check::ParseOutcome parsed = gyro_check::parse_certificate(cert_in);
    if (!parsed.ok) {
        std::cout << "reject: " << parsed.reason << "\n";
        return 1;
    }
    gyro_check::CheckResult result = gyro_check::check_table(table, parsed.cert);
    if (result.accept) {
        std::cout << "accept\n";
        return 0;
    }
    std::cout << "reject: " << result.reason << "\n";
    return 1;
}
