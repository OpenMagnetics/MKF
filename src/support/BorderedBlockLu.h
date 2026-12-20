#pragma once
#include <complex>
#include <cstddef>
#include <memory>
#include <vector>

namespace OpenMagnetics {

// Direct solver for a block-diagonal system bordered by a few shared unknowns, as the preconditioner of the width cells'
// parallel split: each block (a group of neighbouring turns) is dense and couples to the others only through the border
// (the strands' and windings' circuit equations).
//     | B_1           C_1 | x_1     r_1
//     |      ...      ... | ...  =  ...
//     |           B_n C_n | x_n     r_n
//     | R_1  ...  R_n  D  | x_b     r_b
// Each block is factored dense in place, with partial pivoting, and the border by its Schur complement
// S = D - sum_i R_i B_i^-1 C_i: the factors take exactly the blocks' own entries, with no fill and no ordering to find.
// A "single" is an unknown whose equation reads only itself and that no other equation reads: just a pivot.
// An unknown named in no block and no single belongs to the border.
class BorderedBlockLu {
  public:
    using Complex = std::complex<double>;
    BorderedBlockLu(size_t size, const std::vector<std::vector<size_t>>& blocks, const std::vector<size_t>& singles);
    ~BorderedBlockLu();
    // Adds a value to an entry. Throws when the entry is none of the structure's (it couples two blocks, or a single).
    void add(size_t row, size_t column, Complex value);
    void scale_rows(const std::vector<double>& scale);
    // Factors the system in place, once: no entry can be added or scaled after. False when a block, a single or the border
    // is singular (a zero or non-finite pivot); solve throws then, as it does before factorize.
    [[nodiscard]] bool factorize();
    void solve(const std::vector<Complex>& rightHandSide, std::vector<Complex>& solution) const;

  private:
    // The dense blocks (Eigen's) stay in the source file.
    struct Data;
    std::unique_ptr<Data> _data;
};
}  // namespace OpenMagnetics
