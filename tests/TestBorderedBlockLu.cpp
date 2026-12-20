#include "support/EigenPrivate.h"
#include "support/BorderedBlockLu.h"
#include <catch2/catch_test_macros.hpp>
#include <complex>
#include <random>
#include <vector>

using namespace OpenMagnetics;

namespace {
using Complex = std::complex<double>;

// Two dense blocks of unknowns interleaved in the numbering, two singles and a border of two: the blocks meet only in
// the border.
const std::vector<std::vector<size_t>> blocks = {{0, 3, 5, 8}, {1, 4, 6}};
const std::vector<size_t> singles = {2, 9};
const std::vector<size_t> border = {7, 10};
constexpr size_t size = 11;

Eigen::MatrixXcd bordered_system() {
    std::mt19937 generator(2897);
    std::normal_distribution<> normal;
    auto value = [&]() { return Complex(normal(generator), normal(generator)); };
    Eigen::MatrixXcd system = Eigen::MatrixXcd::Zero(size, size);
    for (const auto& block : blocks) {
        for (size_t row : block) {
            for (size_t column : block) {
                system(row, column) = value();
            }
            for (size_t shared : border) {
                system(row, shared) = value();
                system(shared, row) = value();
            }
        }
    }
    for (size_t row : border) {
        for (size_t column : border) {
            system(row, column) = value();
        }
    }
    // A circuit equation reads no current of its own: a zero pivot, that only row exchanges survive.
    system(0, 0) = 0;
    system(7, 7) = 0;
    for (size_t single : singles) {
        system(single, single) = value();
    }
    return system;
}

void fill(BorderedBlockLu& solver, const Eigen::MatrixXcd& system) {
    for (size_t row = 0; row < size; ++row) {
        for (size_t column = 0; column < size; ++column) {
            if (system(row, column) != 0.0) {
                solver.add(row, column, 0.25 * system(row, column));
                solver.add(row, column, 0.75 * system(row, column));
            }
        }
    }
}
}  // namespace

TEST_CASE("Bordered_Block_Lu_Solves_What_A_Dense_Lu_Solves", "[support][parallel-split][bordered-block-lu]") {
    const Eigen::MatrixXcd system = bordered_system();
    std::vector<double> scale;
    for (size_t row = 0; row < size; ++row) {
        scale.push_back(1.0 / (1.0 + static_cast<double>(row)));
    }
    BorderedBlockLu solver(size, blocks, singles);
    fill(solver, system);
    solver.scale_rows(scale);
    REQUIRE(solver.factorize());
    std::vector<Complex> rightHandSide;
    Eigen::VectorXcd dense(size);
    for (size_t row = 0; row < size; ++row) {
        rightHandSide.emplace_back(1.0 + static_cast<double>(row), -2.0);
        dense(row) = rightHandSide[row] / scale[row];
    }
    const Eigen::VectorXcd expected = system.fullPivLu().solve(dense);
    std::vector<Complex> solution;
    solver.solve(rightHandSide, solution);
    REQUIRE(solution.size() == size);
    for (size_t row = 0; row < size; ++row) {
        CHECK(std::abs(solution[row] - expected(row)) <= 1e-12 * expected.norm());
    }
}

TEST_CASE("Bordered_Block_Lu_Refuses_A_Singular_System_And_A_Coupling_Between_Blocks", "[support][parallel-split][bordered-block-lu]") {
    std::vector<Complex> solution;
    const std::vector<Complex> rightHandSide(size, 1.0);
    auto refuses = [&](const Eigen::MatrixXcd& system) {
        BorderedBlockLu solver(size, blocks, singles);
        fill(solver, system);
        CHECK_FALSE(solver.factorize());
        CHECK_THROWS(solver.solve(rightHandSide, solution));
    };
    SECTION("a block without a pivot for one of its unknowns") {
        Eigen::MatrixXcd system = bordered_system();
        for (size_t row : blocks[1]) {
            system(row, 6) = 0;
        }
        refuses(system);
    }
    SECTION("the same in a block that never meets the border, which cannot show it") {
        Eigen::MatrixXcd system = bordered_system();
        for (size_t row : blocks[1]) {
            system(row, 6) = 0;
            for (size_t shared : border) {
                system(row, shared) = 0;
                system(shared, row) = 0;
            }
        }
        refuses(system);
    }
    SECTION("a single without a pivot") {
        Eigen::MatrixXcd system = bordered_system();
        system(9, 9) = 0;
        refuses(system);
    }
    SECTION("a border equation that reads nothing") {
        Eigen::MatrixXcd system = bordered_system();
        system.row(10).setZero();
        refuses(system);
    }
    SECTION("an entry the structure has no place for") {
        BorderedBlockLu solver(size, blocks, singles);
        CHECK_THROWS(solver.add(0, 1, 1.0));
        CHECK_THROWS(solver.add(2, 0, 1.0));
    }
    SECTION("a use out of order") {
        BorderedBlockLu solver(size, blocks, singles);
        CHECK_THROWS(solver.solve(rightHandSide, solution));
        fill(solver, bordered_system());
        REQUIRE(solver.factorize());
        CHECK_THROWS(solver.add(0, 0, 1.0));
        CHECK_THROWS(solver.scale_rows(std::vector<double>(size, 1.0)));
        CHECK_THROWS(solver.factorize());
    }
}
