#include "support/BorderedBlockLu.h"
#include "support/EigenPrivate.h"
#include "support/Exceptions.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>

namespace OpenMagnetics {
namespace {
constexpr size_t inBorder = std::numeric_limits<size_t>::max();
constexpr size_t inSingles = inBorder - 1;

// The position of a border unknown in a block's list of them, added when new.
Eigen::Index border_position(std::vector<size_t>& list, size_t borderIndex) {
    const auto found = std::find(list.begin(), list.end(), borderIndex);
    if (found != list.end()) {
        return static_cast<Eigen::Index>(found - list.begin());
    }
    list.push_back(borderIndex);
    return static_cast<Eigen::Index>(list.size() - 1);
}

bool usable(std::complex<double> pivot) {
    const double magnitude = std::abs(pivot);
    return magnitude > 0 && std::isfinite(magnitude);
}

bool regular(const Eigen::MatrixXcd& factored) {
    for (Eigen::Index pivot = 0; pivot < factored.rows(); ++pivot) {
        if (!usable(factored(pivot, pivot))) {
            return false;
        }
    }
    return true;
}
}  // namespace

struct MKF_EIGEN_PRIVATE BorderedBlockLu::Data {
    using InPlaceLu = Eigen::PartialPivLU<Eigen::Ref<Eigen::MatrixXcd>>;
    struct MKF_EIGEN_PRIVATE Block {
        std::vector<size_t> unknowns;
        std::vector<size_t> borderColumns;  // the border's unknowns its rows read
        std::vector<size_t> borderRows;     // the border's equations that read it
        Eigen::MatrixXcd matrix;
        Eigen::MatrixXcd toBorder;    // unknowns x borderColumns; after factorize, B^-1 C
        Eigen::MatrixXcd fromBorder;  // borderRows x unknowns
        std::unique_ptr<InPlaceLu> factors;
    };
    // Per unknown, where it belongs (its block, the singles or the border) and its position there.
    std::vector<size_t> blockPerUnknown;
    std::vector<size_t> indexInBlock;
    std::vector<Block> blocks;
    std::vector<size_t> singles;
    std::vector<Complex> singlePivots;
    std::vector<size_t> border;
    Eigen::MatrixXcd borderMatrix;  // D; after factorize, the Schur complement's factors
    std::unique_ptr<InPlaceLu> borderFactors;
    bool overwritten = false;  // factorize has taken the matrices' storage for the factors
    void require_entries() const {
        if (overwritten) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Bordered block LU: the entries are gone, the system was already factored");
        }
    }
};

BorderedBlockLu::BorderedBlockLu(size_t size, const std::vector<std::vector<size_t>>& blocks, const std::vector<size_t>& singles)
    : _data(std::make_unique<Data>()) {
    _data->blockPerUnknown.assign(size, inBorder);
    _data->indexInBlock.assign(size, 0);
    _data->blocks.resize(blocks.size());
    _data->singles = singles;
    _data->singlePivots.assign(singles.size(), 0.0);
    for (size_t index = 0; index < singles.size(); ++index) {
        const size_t unknown = singles[index];
        if (unknown >= size || _data->blockPerUnknown[unknown] != inBorder) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Bordered block LU: single " + std::to_string(unknown) + " is out of range or repeated");
        }
        _data->blockPerUnknown[unknown] = inSingles;
        _data->indexInBlock[unknown] = index;
    }
    for (size_t block = 0; block < blocks.size(); ++block) {
        for (size_t unknown : blocks[block]) {
            if (unknown >= size || _data->blockPerUnknown[unknown] != inBorder) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Bordered block LU: unknown " + std::to_string(unknown) + " is out of range or in two blocks");
            }
            _data->blockPerUnknown[unknown] = block;
            _data->indexInBlock[unknown] = _data->blocks[block].unknowns.size();
            _data->blocks[block].unknowns.push_back(unknown);
        }
        const auto blockSize = static_cast<Eigen::Index>(blocks[block].size());
        _data->blocks[block].matrix = Eigen::MatrixXcd::Zero(blockSize, blockSize);
        _data->blocks[block].toBorder.resize(blockSize, 0);
        _data->blocks[block].fromBorder.resize(0, blockSize);
    }
    for (size_t unknown = 0; unknown < size; ++unknown) {
        if (_data->blockPerUnknown[unknown] == inBorder) {
            _data->indexInBlock[unknown] = _data->border.size();
            _data->border.push_back(unknown);
        }
    }
    _data->borderMatrix = Eigen::MatrixXcd::Zero(static_cast<Eigen::Index>(_data->border.size()), static_cast<Eigen::Index>(_data->border.size()));
}

BorderedBlockLu::~BorderedBlockLu() = default;

void BorderedBlockLu::add(size_t row, size_t column, Complex value) {
    _data->require_entries();
    const size_t rowBlock = _data->blockPerUnknown.at(row);
    const size_t columnBlock = _data->blockPerUnknown.at(column);
    const auto rowIndex = static_cast<Eigen::Index>(_data->indexInBlock[row]);
    const auto columnIndex = static_cast<Eigen::Index>(_data->indexInBlock[column]);
    if (rowBlock == inSingles || columnBlock == inSingles) {
        if (row != column) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Bordered block LU: entry (" + std::to_string(row) + ", " + std::to_string(column) + ") couples a single");
        }
        _data->singlePivots[_data->indexInBlock[row]] += value;
    }
    else if (rowBlock == inBorder && columnBlock == inBorder) {
        _data->borderMatrix(rowIndex, columnIndex) += value;
    }
    else if (rowBlock == inBorder) {
        auto& block = _data->blocks[columnBlock];
        const Eigen::Index position = border_position(block.borderRows, _data->indexInBlock[row]);
        if (position == block.fromBorder.rows()) {
            block.fromBorder.conservativeResize(position + 1, Eigen::NoChange);
            block.fromBorder.row(position).setZero();
        }
        block.fromBorder(position, columnIndex) += value;
    }
    else if (columnBlock == inBorder) {
        auto& block = _data->blocks[rowBlock];
        const Eigen::Index position = border_position(block.borderColumns, _data->indexInBlock[column]);
        if (position == block.toBorder.cols()) {
            block.toBorder.conservativeResize(Eigen::NoChange, position + 1);
            block.toBorder.col(position).setZero();
        }
        block.toBorder(rowIndex, position) += value;
    }
    else if (rowBlock == columnBlock) {
        _data->blocks[rowBlock].matrix(rowIndex, columnIndex) += value;
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Bordered block LU: entry (" + std::to_string(row) + ", " + std::to_string(column) + ") couples two blocks");
    }
}

void BorderedBlockLu::scale_rows(const std::vector<double>& scale) {
    _data->require_entries();
    for (auto& block : _data->blocks) {
        for (size_t index = 0; index < block.unknowns.size(); ++index) {
            const double rowScale = scale.at(block.unknowns[index]);
            block.matrix.row(static_cast<Eigen::Index>(index)) *= rowScale;
            block.toBorder.row(static_cast<Eigen::Index>(index)) *= rowScale;
        }
        for (size_t position = 0; position < block.borderRows.size(); ++position) {
            block.fromBorder.row(static_cast<Eigen::Index>(position)) *= scale.at(_data->border[block.borderRows[position]]);
        }
    }
    for (size_t index = 0; index < _data->singles.size(); ++index) {
        _data->singlePivots[index] *= scale.at(_data->singles[index]);
    }
    for (size_t index = 0; index < _data->border.size(); ++index) {
        _data->borderMatrix.row(static_cast<Eigen::Index>(index)) *= scale.at(_data->border[index]);
    }
}

bool BorderedBlockLu::factorize() {
    _data->require_entries();
    _data->overwritten = true;
    for (const auto& pivot : _data->singlePivots) {
        if (!usable(pivot)) {
            return false;
        }
    }
    for (auto& block : _data->blocks) {
        block.factors = std::make_unique<Data::InPlaceLu>(block.matrix);
        if (!regular(block.matrix)) {
            return false;
        }
        block.toBorder = block.factors->solve(block.toBorder).eval();
        const Eigen::MatrixXcd update = block.fromBorder * block.toBorder;
        for (size_t row = 0; row < block.borderRows.size(); ++row) {
            for (size_t column = 0; column < block.borderColumns.size(); ++column) {
                _data->borderMatrix(static_cast<Eigen::Index>(block.borderRows[row]), static_cast<Eigen::Index>(block.borderColumns[column])) -=
                    update(static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(column));
            }
        }
    }
    auto borderFactors = std::make_unique<Data::InPlaceLu>(_data->borderMatrix);
    if (!regular(_data->borderMatrix)) {
        return false;
    }
    _data->borderFactors = std::move(borderFactors);
    return true;
}

void BorderedBlockLu::solve(const std::vector<Complex>& rightHandSide, std::vector<Complex>& solution) const {
    if (!_data->borderFactors) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Bordered block LU: solve without a factorization");
    }
    if (rightHandSide.size() != _data->blockPerUnknown.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Bordered block LU: the right-hand side has " + std::to_string(rightHandSide.size()) + " rows of " + std::to_string(_data->blockPerUnknown.size()));
    }
    solution.resize(_data->blockPerUnknown.size());
    for (size_t index = 0; index < _data->singles.size(); ++index) {
        solution[_data->singles[index]] = rightHandSide[_data->singles[index]] / _data->singlePivots[index];
    }
    Eigen::VectorXcd border(static_cast<Eigen::Index>(_data->border.size()));
    for (size_t index = 0; index < _data->border.size(); ++index) {
        border[static_cast<Eigen::Index>(index)] = rightHandSide[_data->border[index]];
    }
    std::vector<Eigen::VectorXcd> perBlock(_data->blocks.size());
    for (size_t blockIndex = 0; blockIndex < _data->blocks.size(); ++blockIndex) {
        const auto& block = _data->blocks[blockIndex];
        Eigen::VectorXcd own(static_cast<Eigen::Index>(block.unknowns.size()));
        for (size_t index = 0; index < block.unknowns.size(); ++index) {
            own[static_cast<Eigen::Index>(index)] = rightHandSide[block.unknowns[index]];
        }
        perBlock[blockIndex] = block.factors->solve(own);
        const Eigen::VectorXcd update = block.fromBorder * perBlock[blockIndex];
        for (size_t row = 0; row < block.borderRows.size(); ++row) {
            border[static_cast<Eigen::Index>(block.borderRows[row])] -= update[static_cast<Eigen::Index>(row)];
        }
    }
    const Eigen::VectorXcd borderSolution = _data->borderFactors->solve(border);
    for (size_t index = 0; index < _data->border.size(); ++index) {
        solution[_data->border[index]] = borderSolution[static_cast<Eigen::Index>(index)];
    }
    for (size_t blockIndex = 0; blockIndex < _data->blocks.size(); ++blockIndex) {
        const auto& block = _data->blocks[blockIndex];
        auto& own = perBlock[blockIndex];
        for (size_t column = 0; column < block.borderColumns.size(); ++column) {
            own.noalias() -= block.toBorder.col(static_cast<Eigen::Index>(column)) * borderSolution[static_cast<Eigen::Index>(block.borderColumns[column])];
        }
        for (size_t index = 0; index < block.unknowns.size(); ++index) {
            solution[block.unknowns[index]] = own[static_cast<Eigen::Index>(index)];
        }
    }
}
}  // namespace OpenMagnetics
