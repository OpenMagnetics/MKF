#include "support/HierarchicalMatrix.h"
#include "support/Exceptions.h"
#include "support/Settings.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <exception>
#include <mutex>
#include <numeric>
#include <optional>
#include <random>
#include <string>
#include <thread>
#include <type_traits>
#include <unordered_map>

namespace OpenMagnetics {

namespace {
// Clusters of at most this many points are leaves.
constexpr size_t leafSize = 32;
// A pair of clusters is far when the larger of their diagonals is at most this times the distance between their boxes.
// A far pair that does not compress to the tolerance is split anyway (and its sampled entries guard the ones that do).
constexpr double admissibility = 2.0;
// Entries checked per low-rank block against the kernel.
constexpr size_t checkedEntries = 12;
// The cross approximation stops at terms this much smaller than the tolerance. Its error estimate is the norm of the whole
// block, and columns much smaller than the rest (a conductor's charges beside its currents) carry solutions as large: stopped
// at the tolerance itself, one block left a turn of a flyback's two-section winding with 1.5 times its loss (ABT #4191).
constexpr double crossApproximationStop = 0.01;
constexpr size_t minimumSharedEntries = SharedBuildTasks::minimumSharedEntries;
unsigned build_threads() {
#if defined(__EMSCRIPTEN__) && !defined(__EMSCRIPTEN_PTHREADS__)
    return 1;  // a build without threads: the calling thread builds every part, the same way
#else
    // Settings::get_maximum_threads, the calling thread included, and no more than the machine has.
    const size_t allowed = Settings::GetInstance().get_maximum_threads();
    return static_cast<unsigned>(std::min<size_t>(std::max(1u, std::thread::hardware_concurrency()), allowed));
#endif
}
} // namespace

// Threads that run parts of a build: a part is submitted, any thread of the team runs it, and whoever waits for one runs
// other waiting parts meanwhile. A part never throws (it keeps its exception for whoever waits for it). Each worker works
// under a copy of the creating thread's Settings (Settings::GetInstance is per thread).
class BuildTasks {
  public:
    struct Task {
        std::function<void()> run;
        bool done = false;  // under the team's mutex
    };
    // The workers start with the first task submitted: a build that shares nothing starts no thread.
    explicit BuildTasks(unsigned threads) : _threads(threads), _settings(Settings::GetInstance()) {}
    ~BuildTasks() { stop(); }
    bool shares() const { return _threads > 1; }
    void submit(Task& task) {
        {
            std::lock_guard<std::mutex> lock(_mutex);
            if (!_started) {
                _started = true;
                for (unsigned worker = 1; worker < _threads; ++worker) {
                    _workers.emplace_back([this]() {
                        Settings::GetInstance() = _settings;
                        std::unique_lock<std::mutex> lock(_mutex);
                        while (true) {
                            _changed.wait(lock, [this]() { return _stop || !_queue.empty(); });
                            if (_stop) {
                                return;
                            }
                            run_one(lock);
                        }
                    });
                }
            }
            _queue.push_back(&task);
        }
        _changed.notify_one();
    }
    // Returns when `task` has run, running waiting tasks meanwhile.
    void wait(Task& task) {
        std::unique_lock<std::mutex> lock(_mutex);
        while (!task.done) {
            if (!_queue.empty()) {
                run_one(lock);
                continue;
            }
            _changed.wait(lock, [&]() { return task.done || !_queue.empty(); });
        }
    }

  private:
    void stop() {
        {
            std::lock_guard<std::mutex> lock(_mutex);
            _stop = true;
        }
        _changed.notify_all();
        for (auto& worker : _workers) {
            worker.join();
        }
        _workers.clear();
    }
    // Runs the oldest waiting task (the lock held on entry and on return, released while it runs).
    void run_one(std::unique_lock<std::mutex>& lock) {
        Task* task = _queue.front();
        _queue.pop_front();
        lock.unlock();
        task->run();
        lock.lock();
        task->done = true;
        _changed.notify_all();
    }
    const unsigned _threads;
    const Settings _settings;  // the creating thread's, for the workers
    bool _started = false;
    std::vector<std::thread> _workers;
    std::mutex _mutex;
    std::condition_variable _changed;
    std::deque<Task*> _queue;
    bool _stop = false;
};

namespace {
// The team the calling thread's builds share (SharedBuildTasks::Adoption), if any.
thread_local BuildTasks* adoptedTasks = nullptr;
} // namespace

SharedBuildTasks::SharedBuildTasks(unsigned threads) : _tasks(new BuildTasks(threads + 1)) {}

SharedBuildTasks::~SharedBuildTasks() {
    delete _tasks;
}

unsigned SharedBuildTasks::available_threads() {
    return build_threads();
}

void SharedBuildTasks::run_each(size_t count, const std::function<void(size_t)>& task) {
    std::optional<BuildTasks> own;
    BuildTasks* tasks = adoptedTasks;
    if (!tasks && count > 1 && build_threads() > 1) {
        own.emplace(build_threads());
        tasks = &own.value();
    }
    if (!tasks || !tasks->shares() || count < 2) {
        for (size_t index = 0; index < count; ++index) {
            task(index);
        }
        return;
    }
    std::vector<BuildTasks::Task> calls(count);
    size_t submitted = 0;
    try {
        for (; submitted < count; ++submitted) {
            calls[submitted].run = [&task, submitted]() { task(submitted); };
            tasks->submit(calls[submitted]);
        }
    }
    catch (...) {
        for (size_t index = 0; index < submitted; ++index) {
            tasks->wait(calls[index]);  // the calls queued so far, before the exception leaves
        }
        throw;
    }
    for (auto& call : calls) {
        tasks->wait(call);
    }
}

SharedBuildTasks::Adoption::Adoption(SharedBuildTasks& team) : _previous(adoptedTasks) {
    adoptedTasks = team._tasks;
}

SharedBuildTasks::Adoption::~Adoption() {
    adoptedTasks = _previous;
}

std::vector<HierarchicalMatrix::Cluster> HierarchicalMatrix::build_clusters(const std::vector<std::array<double, 2>>& points, std::vector<size_t>& order, const PointForm& form) {
    order.resize(points.size());
    std::iota(order.begin(), order.end(), 0);
    std::vector<Cluster> clusters;
    if (points.empty()) {
        return clusters;
    }
    std::vector<size_t> formPerPoint(points.size(), 0);
    if (form) {
        for (size_t point = 0; point < points.size(); ++point) {
            formPerPoint[point] = form(points[point]);
        }
    }
    std::function<int(size_t, size_t)> build = [&](size_t begin, size_t end) -> int {
        Cluster cluster;
        cluster.begin = begin;
        cluster.end = end;
        cluster.minimumX = cluster.maximumX = points[order[begin]][0];
        cluster.minimumY = cluster.maximumY = points[order[begin]][1];
        for (size_t index = begin; index < end; ++index) {
            const auto& point = points[order[index]];
            if (!std::isfinite(point[0]) || !std::isfinite(point[1])) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Hierarchical matrix: a point has no finite position");
            }
            cluster.minimumX = std::min(cluster.minimumX, point[0]);
            cluster.maximumX = std::max(cluster.maximumX, point[0]);
            cluster.minimumY = std::min(cluster.minimumY, point[1]);
            cluster.maximumY = std::max(cluster.maximumY, point[1]);
        }
        const auto first = order.begin() + static_cast<std::ptrdiff_t>(begin);
        const auto last = order.begin() + static_cast<std::ptrdiff_t>(end);
        const auto [lowestForm, highestForm] =
            std::minmax_element(first, last, [&](size_t a, size_t b) { return formPerPoint[a] < formPerPoint[b]; });
        const size_t splitForm = formPerPoint[*lowestForm];
        cluster.mixedForms = splitForm != formPerPoint[*highestForm];
        const int index = static_cast<int>(clusters.size());
        clusters.push_back(cluster);
        if (cluster.mixedForms) {
            // Cut by form before by position, down to clusters of one form.
            const auto cut = std::stable_partition(first, last, [&](size_t point) { return formPerPoint[point] == splitForm; });
            const size_t middle = static_cast<size_t>(cut - order.begin());
            const int firstChild = build(begin, middle);
            const int secondChild = build(middle, end);
            clusters[static_cast<size_t>(index)].first = firstChild;
            clusters[static_cast<size_t>(index)].second = secondChild;
            return index;
        }
        const double extentX = cluster.maximumX - cluster.minimumX;
        const double extentY = cluster.maximumY - cluster.minimumY;
        if (end - begin > leafSize && (extentX > 0 || extentY > 0)) {
            const size_t axis = extentX >= extentY ? 0 : 1;
            const size_t middle = begin + (end - begin) / 2;
            std::nth_element(order.begin() + static_cast<std::ptrdiff_t>(begin), order.begin() + static_cast<std::ptrdiff_t>(middle),
                             order.begin() + static_cast<std::ptrdiff_t>(end),
                             [&](size_t a, size_t b) { return points[a][axis] < points[b][axis] || (points[a][axis] == points[b][axis] && a < b); });
            const int first = build(begin, middle);
            const int second = build(middle, end);
            clusters[static_cast<size_t>(index)].first = first;
            clusters[static_cast<size_t>(index)].second = second;
        }
        return index;
    };
    build(0, points.size());
    return clusters;
}

// The kernel's entries of one block, kept as they are evaluated (`count` values per entry), so no entry is evaluated twice.
// The block spans the rows [rowBegin, rowBegin + rows) and the columns [columnBegin, columnBegin + columns) in cluster
// order. A block split after a failed approximation is the `enclosing` one of its parts: they take the entries it
// evaluated instead of evaluating them again. `keep` false keeps nothing (every get evaluates, or reads the enclosing).
class BlockEntries {
  public:
    BlockEntries(size_t rowBegin, size_t rows, size_t columnBegin, size_t columns, size_t count, bool keep, const BlockEntries* enclosing)
        : _rowBegin(rowBegin), _columnBegin(columnBegin), _columns(columns), _count(count), _keep(keep), _enclosing(enclosing) {
        _scratch.resize(count);
        // A large block keeps the entries it evaluates by index (an approximation evaluates a few of its rows and columns).
        _dense = _keep && rows * columns <= maximumDenseEntries;
        if (_dense) {
            _known.assign(rows * columns, false);
            _values.resize(rows * columns * count);
        }
    }
    template <typename Evaluate> double get(size_t i, size_t j, size_t index, const Evaluate& evaluate) {
        if (!_keep) {
            fill(i, j, _scratch.data(), evaluate);
            return _scratch[index];
        }
        const size_t entry = i * _columns + j;
        if (_dense) {
            if (!_known[entry]) {
                fill(i, j, _values.data() + entry * _count, evaluate);
                _known[entry] = true;
            }
            return _values[entry * _count + index];
        }
        auto found = _sparse.find(entry);
        if (found == _sparse.end()) {
            fill(i, j, _scratch.data(), evaluate);
            found = _sparse.emplace(entry, _scratch).first;
        }
        return found->second[index];
    }
    // The entry at row `row` and column `column` (cluster order) when this block or an enclosing one evaluated it.
    const double* find(size_t row, size_t column) const {
        if (_keep) {
            const size_t entry = (row - _rowBegin) * _columns + (column - _columnBegin);
            if (_dense) {
                if (_known[entry]) {
                    return _values.data() + entry * _count;
                }
            }
            else {
                auto found = _sparse.find(entry);
                if (found != _sparse.end()) {
                    return found->second.data();
                }
            }
        }
        return _enclosing ? _enclosing->find(row, column) : nullptr;
    }

  private:
    template <typename Evaluate> void fill(size_t i, size_t j, double* values, const Evaluate& evaluate) const {
        if (_enclosing) {
            if (const double* known = _enclosing->find(_rowBegin + i, _columnBegin + j)) {
                std::copy(known, known + _count, values);
                return;
            }
        }
        evaluate(values);
    }
    static constexpr size_t maximumDenseEntries = size_t(1) << 20;
    size_t _rowBegin;
    size_t _columnBegin;
    size_t _columns;
    size_t _count;
    bool _keep;
    const BlockEntries* _enclosing;
    bool _dense = false;
    std::vector<bool> _known;
    std::vector<double> _values;
    std::vector<double> _scratch;
    std::unordered_map<size_t, std::vector<double>> _sparse;
};

// Marks the clusters that hold a point flagged impure (all of them without a purity), and gives the team that builds the
// pure parts: the one the calling thread adopted, or `own`, made here, or none (one thread).
BuildTasks* HierarchicalMatrix::flag_impure_clusters(const std::optional<EntryPurity>& purity, std::optional<BuildTasks>& own) {
    if (!purity) {
        for (auto& cluster : _rowClusters) {
            cluster.impure = true;
        }
        for (auto& cluster : _columnClusters) {
            cluster.impure = true;
        }
        return nullptr;
    }
    if (purity->impureRows.size() != _rows || purity->impureColumns.size() != _columns) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Hierarchical matrix: the entries' purity does not match the matrix");
    }
    // A cluster is impure when it holds a flagged point: its descendants' ranges lie within its own.
    auto flag = [](std::vector<Cluster>& clusters, const std::vector<size_t>& order, const std::vector<char>& impure) {
        for (auto& cluster : clusters) {
            for (size_t index = cluster.begin; index < cluster.end && !cluster.impure; ++index) {
                cluster.impure = impure[order[index]] != 0;
            }
        }
    };
    flag(_rowClusters, _rowOrder, purity->impureRows);
    flag(_columnClusters, _columnOrder, purity->impureColumns);
    if (adoptedTasks) {
        return adoptedTasks;
    }
    if (build_threads() > 1) {
        own.emplace(build_threads());
        return &own.value();
    }
    return nullptr;
}

HierarchicalMatrix::HierarchicalMatrix(const std::vector<std::array<double, 2>>& rowPoints, const std::vector<std::array<double, 2>>& columnPoints,
                                       const Entry& entry, double tolerance, const PointForm& form, const std::optional<EntryPurity>& purity)
    : _rows(rowPoints.size()), _columns(columnPoints.size()), _tolerance(tolerance) {
    if (!(tolerance > 0) || !(tolerance < 1)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Hierarchical matrix: the tolerance must lie between 0 and 1");
    }
    _rowClusters = build_clusters(rowPoints, _rowOrder, form);
    _columnClusters = build_clusters(columnPoints, _columnOrder, form);
    if (_rows > 0 && _columns > 0) {
        std::optional<BuildTasks> tasks;
        _tasks = flag_impure_clusters(purity, tasks);
        try {
            build_blocks(0, 0, entry, nullptr, _blocks);
        }
        catch (...) {
            _tasks = nullptr;
            throw;
        }
        _tasks = nullptr;
    }
}

bool HierarchicalMatrix::admissible(size_t rowCluster, size_t columnCluster) const {
    const Cluster& rows = _rowClusters[rowCluster];
    const Cluster& columns = _columnClusters[columnCluster];
    if (rows.mixedForms || columns.mixedForms) {
        return false;
    }
    const double rowDiagonal = std::hypot(rows.maximumX - rows.minimumX, rows.maximumY - rows.minimumY);
    const double columnDiagonal = std::hypot(columns.maximumX - columns.minimumX, columns.maximumY - columns.minimumY);
    const double gapX = std::max({0.0, rows.minimumX - columns.maximumX, columns.minimumX - rows.maximumX});
    const double gapY = std::max({0.0, rows.minimumY - columns.maximumY, columns.minimumY - rows.maximumY});
    const double distance = std::hypot(gapX, gapY);
    return distance > 0 && std::max(rowDiagonal, columnDiagonal) <= admissibility * distance;
}

// Which of the two clusters to split: the larger (a leaf is not split). Only called when one of them is not a leaf.
bool HierarchicalMatrix::split_rows(size_t rowCluster, size_t columnCluster) const {
    const Cluster& rows = _rowClusters[rowCluster];
    const Cluster& columns = _columnClusters[columnCluster];
    const double rowDiagonal = std::hypot(rows.maximumX - rows.minimumX, rows.maximumY - rows.minimumY);
    const double columnDiagonal = std::hypot(columns.maximumX - columns.minimumX, columns.maximumY - columns.minimumY);
    return rows.first >= 0 && (columns.first < 0 || rowDiagonal >= columnDiagonal);
}

void HierarchicalMatrix::build_blocks(size_t rowCluster, size_t columnCluster, const Entry& entry, const BlockEntries* enclosing, std::vector<Block>& blocks) {
    const Cluster& rows = _rowClusters[rowCluster];
    const Cluster& columns = _columnClusters[columnCluster];
    const size_t numberRows = rows.end - rows.begin;
    const size_t numberColumns = columns.end - columns.begin;
    const bool leaves = rows.first < 0 && columns.first < 0;
    const bool admissiblePair = admissible(rowCluster, columnCluster);
    // A pair of leaves that does not compress is stored dense: the entries its approximation evaluated are kept for that.
    // A larger pair that does not compress is split: its blocks take the entries it evaluated.
    BlockEntries entries(rows.begin, numberRows, columns.begin, numberColumns, 1, leaves || admissiblePair, enclosing);
    auto block_entry = [&](size_t i, size_t j) {
        return entries.get(i, j, 0, [&](double* values) { values[0] = entry(_rowOrder[rows.begin + i], _columnOrder[columns.begin + j]); });
    };
    if (admissiblePair) {
        Block block;
        block.rowCluster = rowCluster;
        block.columnCluster = columnCluster;
        if (approximate(block, block_entry)) {
            blocks.push_back(std::move(block));
            return;
        }
    }
    if (leaves) {
        Block block;
        block.rowCluster = rowCluster;
        block.columnCluster = columnCluster;
        block.dense.resize(numberRows * numberColumns);
        for (size_t i = 0; i < numberRows; ++i) {
            for (size_t j = 0; j < numberColumns; ++j) {
                block.dense[i * numberColumns + j] = block_entry(i, j);
            }
        }
        blocks.push_back(std::move(block));
        return;
    }
    std::array<std::pair<size_t, size_t>, 2> parts;
    if (split_rows(rowCluster, columnCluster)) {
        parts = {{{static_cast<size_t>(rows.first), columnCluster}, {static_cast<size_t>(rows.second), columnCluster}}};
    }
    else {
        parts = {{{rowCluster, static_cast<size_t>(columns.first)}, {rowCluster, static_cast<size_t>(columns.second)}}};
    }
    // A part whose entries are all pure and that is large is handed to the team; the others are built here, in order (the
    // impure entries keep the order of the build). The parts' blocks follow in build order, and of the exceptions the
    // first part's, as the build in order would meet it.
    std::array<std::vector<Block>, 2> partBlocks;
    std::array<std::exception_ptr, 2> thrown;
    std::array<std::optional<BuildTasks::Task>, 2> shared;
    for (size_t part = 0; part < parts.size(); ++part) {
        const auto [partRows, partColumns] = parts[part];
        const Cluster& rowPart = _rowClusters[partRows];
        const Cluster& columnPart = _columnClusters[partColumns];
        const bool pure = !(rowPart.impure && columnPart.impure);
        if (_tasks && _tasks->shares() && pure && (rowPart.end - rowPart.begin) * (columnPart.end - columnPart.begin) >= minimumSharedEntries) {
            shared[part].emplace();
            shared[part]->run = [this, &entry, &entries, &partBlocks, &thrown, part, partRows, partColumns]() {
                try {
                    build_blocks(partRows, partColumns, entry, &entries, partBlocks[part]);
                }
                catch (...) {
                    thrown[part] = std::current_exception();
                }
            };
            try {
                _tasks->submit(shared[part].value());
            }
            catch (...) {
                shared[part].reset();  // not queued
                thrown[part] = std::current_exception();
                break;
            }
            continue;
        }
        try {
            build_blocks(partRows, partColumns, entry, &entries, partBlocks[part]);
        }
        catch (...) {
            thrown[part] = std::current_exception();
            break;  // the build in order stops here
        }
    }
    for (auto& task : shared) {
        if (task) {
            _tasks->wait(task.value());
        }
    }
    for (size_t part = 0; part < parts.size(); ++part) {
        if (thrown[part]) {
            std::rethrow_exception(thrown[part]);
        }
        for (auto& block : partBlocks[part]) {
            blocks.push_back(std::move(block));
        }
    }
}

std::vector<HierarchicalMatrix> HierarchicalMatrix::build_set(const std::vector<std::array<double, 2>>& rowPoints, const std::vector<std::array<double, 2>>& columnPoints,
                                                              const MultiEntry& entry, size_t count, double tolerance, const PointForm& form,
                                                              const std::optional<EntryPurity>& purity) {
    if (count == 0) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Hierarchical matrix: a set needs at least one matrix");
    }
    if (!(tolerance > 0) || !(tolerance < 1)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Hierarchical matrix: the tolerance must lie between 0 and 1");
    }
    HierarchicalMatrix shape;
    shape._rows = rowPoints.size();
    shape._columns = columnPoints.size();
    shape._tolerance = tolerance;
    shape._rowClusters = build_clusters(rowPoints, shape._rowOrder, form);
    shape._columnClusters = build_clusters(columnPoints, shape._columnOrder, form);
    std::optional<BuildTasks> ownTasks;
    BuildTasks* tasks = shape.flag_impure_clusters(purity, ownTasks);
    std::vector<HierarchicalMatrix> matrices(count, shape);
    if (shape._rows > 0 && shape._columns > 0) {
        std::vector<std::vector<Block>> blocksPerMatrix(count);
        build_set_blocks(matrices, 0, 0, entry, nullptr, tasks, blocksPerMatrix);
        for (size_t index = 0; index < count; ++index) {
            matrices[index]._blocks = std::move(blocksPerMatrix[index]);
        }
    }
    return matrices;
}

void HierarchicalMatrix::build_set_blocks(const std::vector<HierarchicalMatrix>& matrices, size_t rowCluster, size_t columnCluster, const MultiEntry& entry,
                                          const BlockEntries* enclosing, BuildTasks* tasks, std::vector<std::vector<Block>>& blocksPerMatrix) {
    const HierarchicalMatrix& shape = matrices.front();
    const Cluster& rows = shape._rowClusters[rowCluster];
    const Cluster& columns = shape._columnClusters[columnCluster];
    const size_t count = matrices.size();
    const size_t numberRows = rows.end - rows.begin;
    const size_t numberColumns = columns.end - columns.begin;
    const bool leaves = rows.first < 0 && columns.first < 0;
    // The kernel gives every matrix's entry at once: the entries one approximation evaluates serve the others, and a pair
    // of leaves stored dense reuses them all.
    const bool admissiblePair = shape.admissible(rowCluster, columnCluster);
    BlockEntries entries(rows.begin, numberRows, columns.begin, numberColumns, count, leaves || admissiblePair, enclosing);
    auto evaluate = [&](size_t i, size_t j) {
        return [&, i, j](double* values) { entry(shape._rowOrder[rows.begin + i], shape._columnOrder[columns.begin + j], values); };
    };
    if (admissiblePair) {
        // Every matrix in low rank, or none: the set keeps one partition.
        std::vector<Block> blocks(count);
        bool allLowRank = true;
        for (size_t index = 0; index < count && allLowRank; ++index) {
            blocks[index].rowCluster = rowCluster;
            blocks[index].columnCluster = columnCluster;
            allLowRank = matrices[index].approximate(blocks[index], [&](size_t i, size_t j) { return entries.get(i, j, index, evaluate(i, j)); });
        }
        if (allLowRank) {
            for (size_t index = 0; index < count; ++index) {
                blocksPerMatrix[index].push_back(std::move(blocks[index]));
            }
            return;
        }
    }
    if (leaves) {
        std::vector<Block> blocks(count);
        for (auto& block : blocks) {
            block.rowCluster = rowCluster;
            block.columnCluster = columnCluster;
            block.dense.resize(numberRows * numberColumns);
        }
        for (size_t i = 0; i < numberRows; ++i) {
            for (size_t j = 0; j < numberColumns; ++j) {
                for (size_t index = 0; index < count; ++index) {
                    blocks[index].dense[i * numberColumns + j] = entries.get(i, j, index, evaluate(i, j));
                }
            }
        }
        for (size_t index = 0; index < count; ++index) {
            blocksPerMatrix[index].push_back(std::move(blocks[index]));
        }
        return;
    }
    std::array<std::pair<size_t, size_t>, 2> parts;
    if (shape.split_rows(rowCluster, columnCluster)) {
        parts = {{{static_cast<size_t>(rows.first), columnCluster}, {static_cast<size_t>(rows.second), columnCluster}}};
    }
    else {
        parts = {{{rowCluster, static_cast<size_t>(columns.first)}, {rowCluster, static_cast<size_t>(columns.second)}}};
    }
    // As in build_blocks: pure large parts on the team, the others here in order, joined in build order.
    std::array<std::vector<std::vector<Block>>, 2> partBlocks{std::vector<std::vector<Block>>(count), std::vector<std::vector<Block>>(count)};
    std::array<std::exception_ptr, 2> thrown;
    std::array<std::optional<BuildTasks::Task>, 2> shared;
    for (size_t part = 0; part < parts.size(); ++part) {
        const auto [partRows, partColumns] = parts[part];
        const Cluster& rowPart = shape._rowClusters[partRows];
        const Cluster& columnPart = shape._columnClusters[partColumns];
        const bool pure = !(rowPart.impure && columnPart.impure);
        if (tasks && tasks->shares() && pure && (rowPart.end - rowPart.begin) * (columnPart.end - columnPart.begin) >= minimumSharedEntries) {
            shared[part].emplace();
            shared[part]->run = [&matrices, &entry, &entries, tasks, &partBlocks, &thrown, part, partRows, partColumns]() {
                try {
                    build_set_blocks(matrices, partRows, partColumns, entry, &entries, tasks, partBlocks[part]);
                }
                catch (...) {
                    thrown[part] = std::current_exception();
                }
            };
            try {
                tasks->submit(shared[part].value());
            }
            catch (...) {
                shared[part].reset();  // not queued
                thrown[part] = std::current_exception();
                break;
            }
            continue;
        }
        try {
            build_set_blocks(matrices, partRows, partColumns, entry, &entries, tasks, partBlocks[part]);
        }
        catch (...) {
            thrown[part] = std::current_exception();
            break;  // the build in order stops here
        }
    }
    for (auto& task : shared) {
        if (task) {
            tasks->wait(task.value());
        }
    }
    for (size_t part = 0; part < parts.size(); ++part) {
        if (thrown[part]) {
            std::rethrow_exception(thrown[part]);
        }
        for (size_t index = 0; index < count; ++index) {
            for (auto& block : partBlocks[part][index]) {
                blocksPerMatrix[index].push_back(std::move(block));
            }
        }
    }
}

// Adaptive cross approximation with partial pivoting. Returns false when the block is not of low rank to the tolerance
// (its rank would reach half its smaller side) or when the approximation misses sampled entries of the kernel.
bool HierarchicalMatrix::approximate(Block& block, const LocalEntry& entry) const {
    const Cluster& rows = _rowClusters[block.rowCluster];
    const Cluster& columns = _columnClusters[block.columnCluster];
    const size_t m = rows.end - rows.begin;
    const size_t n = columns.end - columns.begin;
    const size_t maximumRank = std::min(m, n) / 2;
    if (maximumRank == 0) {
        return false;
    }
    std::vector<double> u;
    std::vector<double> v;
    std::vector<bool> usedRow(m, false);
    size_t rank = 0;
    double normSquared = 0;
    size_t pivotRow = 0;
    size_t consecutiveSmall = 0;
    std::vector<double> rowValues(n);
    std::vector<double> columnValues(m);
    while (rank < maximumRank) {
        usedRow[pivotRow] = true;
        for (size_t j = 0; j < n; ++j) {
            double value = entry(pivotRow, j);
            for (size_t k = 0; k < rank; ++k) {
                value -= u[k * m + pivotRow] * v[k * n + j];
            }
            rowValues[j] = value;
        }
        size_t pivotColumn = 0;
        for (size_t j = 1; j < n; ++j) {
            if (std::abs(rowValues[j]) > std::abs(rowValues[pivotColumn])) {
                pivotColumn = j;
            }
        }
        const double pivot = rowValues[pivotColumn];
        if (pivot == 0) {
            // This row is already represented: try the next unused one.
            auto next = std::find(usedRow.begin(), usedRow.end(), false);
            if (next == usedRow.end()) {
                break;
            }
            pivotRow = static_cast<size_t>(next - usedRow.begin());
            continue;
        }
        for (size_t i = 0; i < m; ++i) {
            double value = entry(i, pivotColumn);
            for (size_t k = 0; k < rank; ++k) {
                value -= u[k * m + i] * v[k * n + pivotColumn];
            }
            columnValues[i] = value;
        }
        // New term u v^T, v = row / pivot, u = column.
        double uNorm = 0;
        double vNorm = 0;
        for (size_t i = 0; i < m; ++i) {
            uNorm += columnValues[i] * columnValues[i];
        }
        for (size_t j = 0; j < n; ++j) {
            rowValues[j] /= pivot;
            vNorm += rowValues[j] * rowValues[j];
        }
        double cross = 0;
        for (size_t k = 0; k < rank; ++k) {
            double uDot = 0;
            double vDot = 0;
            for (size_t i = 0; i < m; ++i) {
                uDot += columnValues[i] * u[k * m + i];
            }
            for (size_t j = 0; j < n; ++j) {
                vDot += rowValues[j] * v[k * n + j];
            }
            cross += uDot * vDot;
        }
        u.insert(u.end(), columnValues.begin(), columnValues.end());
        v.insert(v.end(), rowValues.begin(), rowValues.end());
        ++rank;
        normSquared += uNorm * vNorm + 2 * cross;
        const double termNorm = std::sqrt(uNorm * vNorm);
        // Two terms in a row below the tolerance: one small term can come from a pivot that happens to be poor.
        if (termNorm <= crossApproximationStop * _tolerance * std::sqrt(std::max(normSquared, 0.0))) {
            if (++consecutiveSmall >= 2) {
                break;
            }
        }
        else {
            consecutiveSmall = 0;
        }
        // Next pivot row: the largest of the new column among the unused rows.
        double best = -1;
        bool found = false;
        for (size_t i = 0; i < m; ++i) {
            if (!usedRow[i] && std::abs(columnValues[i]) > best) {
                best = std::abs(columnValues[i]);
                pivotRow = i;
                found = true;
            }
        }
        if (!found) {
            break;
        }
    }
    if (rank >= maximumRank) {
        return false;
    }
    // Check sampled entries against the kernel: ACA estimates its error from the terms it found, and a part of the block
    // its pivots never touched would be missed silently.
    const double entryScale = std::sqrt(std::max(normSquared, 0.0) / static_cast<double>(m * n));
    std::mt19937_64 generator(static_cast<uint64_t>(block.rowCluster) * 1000003u + block.columnCluster);
    for (size_t sample = 0; sample < checkedEntries; ++sample) {
        const size_t i = generator() % m;
        const size_t j = generator() % n;
        double approximation = 0;
        for (size_t k = 0; k < rank; ++k) {
            approximation += u[k * m + i] * v[k * n + j];
        }
        const double exact = entry(i, j);
        if (std::abs(exact - approximation) > 100 * _tolerance * std::max(entryScale, std::abs(exact))) {
            return false;
        }
    }
    block.lowRank = true;
    block.rank = rank;
    block.u = std::move(u);
    block.v = std::move(v);
    return true;
}

void HierarchicalMatrix::add_sparse(size_t row, size_t column, double value) {
    if (row >= _rows || column >= _columns) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Hierarchical matrix: a sparse correction lies outside the matrix");
    }
    _sparseRows.push_back(row);
    _sparseColumns.push_back(column);
    _sparseValues.push_back(value);
}

void HierarchicalMatrix::multiply_add(const std::vector<std::complex<double>>& x, std::vector<std::complex<double>>& y) const {
    multiply_add_batch({&x}, {&y});
}

void HierarchicalMatrix::multiply_add_batch(const std::vector<const std::vector<std::complex<double>>*>& x, const std::vector<std::vector<std::complex<double>>*>& y) const {
    const size_t count = x.size();
    if (y.size() != count) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Hierarchical matrix: as many results as vectors are needed");
    }
    for (size_t vector = 0; vector < count; ++vector) {
        if (x[vector]->size() != _columns || y[vector]->size() != _rows) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Hierarchical matrix: the vectors do not match the matrix");
        }
    }
    if (count == 0) {
        return;
    }
    // In cluster order, real and imaginary parts apart, the vectors interleaved in lanes of `width` (entry j of every vector
    // side by side, the last lane padded with zeros): every block then reads and writes contiguous runs, is read once for
    // all the vectors, and works on whole lanes, so a vector gets the same operations in the same order whichever lane,
    // and whatever company, it has.
    constexpr size_t width = 4;
    const size_t lanes = (count + width - 1) / width;
    const size_t stride = lanes * width;
    std::vector<double> xReal(_columns * stride, 0.0);
    std::vector<double> xImaginary(_columns * stride, 0.0);
    for (size_t j = 0; j < _columns; ++j) {
        for (size_t vector = 0; vector < count; ++vector) {
            const auto value = (*x[vector])[_columnOrder[j]];
            xReal[j * stride + vector] = value.real();
            xImaginary[j * stride + vector] = value.imag();
        }
    }
    std::vector<double> yReal(_rows * stride, 0.0);
    std::vector<double> yImaginary(_rows * stride, 0.0);
    std::vector<double> projectedReal;
    std::vector<double> projectedImaginary;
    // One lane of a block, over its first `used` vectors: a last lane holding one or two vectors leaves its padding out
    // (the browser engine has no vector instructions, so it paid for every padded entry, ABT #4191).
    auto multiply_lane = [&](const Block& block, size_t lane, auto usedVectors) {
        constexpr size_t used = decltype(usedVectors)::value;
        const Cluster& rows = _rowClusters[block.rowCluster];
        const Cluster& columns = _columnClusters[block.columnCluster];
        const size_t m = rows.end - rows.begin;
        const size_t n = columns.end - columns.begin;
        if (block.lowRank) {
            const double* inReal = xReal.data() + columns.begin * stride + lane * width;
            const double* inImaginary = xImaginary.data() + columns.begin * stride + lane * width;
            for (size_t k = 0; k < block.rank; ++k) {
                const double* vk = block.v.data() + k * n;
                double sumReal[used] = {};
                double sumImaginary[used] = {};
                for (size_t j = 0; j < n; ++j) {
                    const double value = vk[j];
                    for (size_t l = 0; l < used; ++l) {
                        sumReal[l] += value * inReal[j * stride + l];
                        sumImaginary[l] += value * inImaginary[j * stride + l];
                    }
                }
                for (size_t l = 0; l < used; ++l) {
                    projectedReal[k * stride + lane * width + l] = sumReal[l];
                    projectedImaginary[k * stride + lane * width + l] = sumImaginary[l];
                }
            }
            double* outReal = yReal.data() + rows.begin * stride + lane * width;
            double* outImaginary = yImaginary.data() + rows.begin * stride + lane * width;
            for (size_t k = 0; k < block.rank; ++k) {
                const double* uk = block.u.data() + k * m;
                double pReal[used];
                double pImaginary[used];
                for (size_t l = 0; l < used; ++l) {
                    pReal[l] = projectedReal[k * stride + lane * width + l];
                    pImaginary[l] = projectedImaginary[k * stride + lane * width + l];
                }
                for (size_t i = 0; i < m; ++i) {
                    const double value = uk[i];
                    for (size_t l = 0; l < used; ++l) {
                        outReal[i * stride + l] += value * pReal[l];
                        outImaginary[i * stride + l] += value * pImaginary[l];
                    }
                }
            }
        }
        else {
            const double* inReal = xReal.data() + columns.begin * stride + lane * width;
            const double* inImaginary = xImaginary.data() + columns.begin * stride + lane * width;
            double* outReal = yReal.data() + rows.begin * stride + lane * width;
            double* outImaginary = yImaginary.data() + rows.begin * stride + lane * width;
            for (size_t i = 0; i < m; ++i) {
                const double* row = block.dense.data() + i * n;
                double sumReal[used] = {};
                double sumImaginary[used] = {};
                for (size_t j = 0; j < n; ++j) {
                    const double value = row[j];
                    for (size_t l = 0; l < used; ++l) {
                        sumReal[l] += value * inReal[j * stride + l];
                        sumImaginary[l] += value * inImaginary[j * stride + l];
                    }
                }
                for (size_t l = 0; l < used; ++l) {
                    outReal[i * stride + l] += sumReal[l];
                    outImaginary[i * stride + l] += sumImaginary[l];
                }
            }
        }
    };
    const size_t vectorsInLastLane = count - (lanes - 1) * width;
    for (const auto& block : _blocks) {
        if (block.lowRank) {
            projectedReal.assign(block.rank * stride, 0.0);
            projectedImaginary.assign(block.rank * stride, 0.0);
        }
        for (size_t lane = 0; lane < lanes; ++lane) {
            if (lane + 1 < lanes || vectorsInLastLane > 2) {
                multiply_lane(block, lane, std::integral_constant<size_t, width>());
            }
            else if (vectorsInLastLane == 2) {
                multiply_lane(block, lane, std::integral_constant<size_t, 2>());
            }
            else {
                multiply_lane(block, lane, std::integral_constant<size_t, 1>());
            }
        }
    }
    for (size_t vector = 0; vector < count; ++vector) {
        auto& out = *y[vector];
        const auto& in = *x[vector];
        for (size_t i = 0; i < _rows; ++i) {
            out[_rowOrder[i]] += std::complex<double>(yReal[i * stride + vector], yImaginary[i * stride + vector]);
        }
        for (size_t index = 0; index < _sparseValues.size(); ++index) {
            out[_sparseRows[index]] += _sparseValues[index] * in[_sparseColumns[index]];
        }
    }
}

size_t HierarchicalMatrix::stored_values() const {
    size_t values = _sparseValues.size();
    for (const auto& block : _blocks) {
        values += block.dense.size() + block.u.size() + block.v.size();
    }
    return values;
}

std::vector<std::complex<double>> solve_gmres(const std::function<void(const std::vector<std::complex<double>>&, std::vector<std::complex<double>>&)>& apply,
                                              const std::function<void(const std::vector<std::complex<double>>&, std::vector<std::complex<double>>&)>& precondition,
                                              const std::vector<std::complex<double>>& rightHandSide, double tolerance, size_t restart,
                                              size_t maximumIterations, size_t* iterations) {
    std::vector<size_t> iterationsPerSystem;
    auto solutions = solve_gmres_batch(
        [&](const std::vector<size_t>&, const std::vector<const std::vector<std::complex<double>>*>& inputs, const std::vector<std::vector<std::complex<double>>*>& outputs) {
            apply(*inputs[0], *outputs[0]);
        },
        {precondition}, {rightHandSide}, tolerance, restart, maximumIterations, &iterationsPerSystem);
    if (iterations) {
        *iterations = iterationsPerSystem[0];
    }
    return std::move(solutions[0]);
}

std::vector<std::vector<std::complex<double>>> solve_gmres_batch(const GmresBatchApply& apply, const std::vector<GmresPrecondition>& precondition,
                                                                 const std::vector<std::vector<std::complex<double>>>& rightHandSides, double tolerance,
                                                                 size_t restart, size_t maximumIterations, std::vector<size_t>* iterations) {
    using Complex = std::complex<double>;
    auto norm = [](const std::vector<Complex>& vector) {
        double sum = 0;
        for (const auto& value : vector) {
            sum += std::norm(value);
        }
        return std::sqrt(sum);
    };
    const size_t count = rightHandSides.size();
    if (precondition.size() != count) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "GMRES: one preconditioner per system is needed");
    }
    // Each system runs the restarted GMRES on its own; they only take their products with A together. A system checks its
    // residual, then runs Arnoldi steps (each one product), then, at the end of a cycle, takes its true residual (one product).
    enum class Phase { Check, Arnoldi, Residual, Done };
    struct System {
        Phase phase = Phase::Check;
        std::vector<Complex> solution;
        std::vector<Complex> residual;
        std::vector<Complex> work;
        std::vector<Complex> preconditioned;
        double rightHandSideNorm = 0;
        size_t done = 0;
        size_t k = 0;
        std::vector<std::vector<Complex>> basis;
        std::vector<std::vector<Complex>> hessenberg;  // column k: h(0..k+1, k)
        std::vector<Complex> cosines;
        std::vector<Complex> sines;
        std::vector<Complex> g;
    };
    std::vector<System> systems(count);
    for (size_t index = 0; index < count; ++index) {
        auto& system = systems[index];
        const size_t n = rightHandSides[index].size();
        system.solution.assign(n, 0.0);
        system.residual = rightHandSides[index];  // x = 0
        system.work.assign(n, 0.0);
        system.preconditioned.assign(n, 0.0);
        system.rightHandSideNorm = norm(rightHandSides[index]);
        if (system.rightHandSideNorm == 0) {
            system.phase = Phase::Done;
        }
    }
    std::vector<size_t> requested;
    std::vector<const std::vector<Complex>*> inputs;
    std::vector<std::vector<Complex>*> outputs;
    while (true) {
        requested.clear();
        inputs.clear();
        outputs.clear();
        for (size_t index = 0; index < count; ++index) {
            auto& system = systems[index];
            if (system.phase == Phase::Check) {
                const double residualNorm = norm(system.residual);
                if (!std::isfinite(residualNorm)) {
                    throw NaNResultException("GMRES: the residual is not finite");
                }
                if (residualNorm <= tolerance * system.rightHandSideNorm) {
                    system.phase = Phase::Done;
                    continue;
                }
                if (system.done >= maximumIterations) {
                    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "GMRES: no convergence to " + std::to_string(tolerance) + " in " +
                                               std::to_string(maximumIterations) + " iterations (residual " +
                                               std::to_string(residualNorm / system.rightHandSideNorm) + ")");
                }
                // Arnoldi on A M^-1, from the current residual.
                system.basis.clear();
                system.basis.reserve(restart + 1);
                system.basis.push_back(system.residual);
                for (auto& value : system.basis.back()) {
                    value /= residualNorm;
                }
                system.hessenberg.clear();
                system.cosines.clear();
                system.sines.clear();
                system.g = {Complex(residualNorm, 0)};
                system.k = 0;
                system.phase = Phase::Arnoldi;
            }
            if (system.phase == Phase::Arnoldi) {
                precondition[index](system.basis[system.k], system.preconditioned);
                std::fill(system.work.begin(), system.work.end(), Complex(0));
                requested.push_back(index);
                inputs.push_back(&system.preconditioned);
                outputs.push_back(&system.work);
            }
            else if (system.phase == Phase::Residual) {
                std::fill(system.work.begin(), system.work.end(), Complex(0));
                requested.push_back(index);
                inputs.push_back(&system.solution);
                outputs.push_back(&system.work);
            }
        }
        if (requested.empty()) {
            break;
        }
        apply(requested, inputs, outputs);
        for (size_t index : requested) {
            auto& system = systems[index];
            const size_t n = system.work.size();
            auto& work = system.work;
            if (system.phase == Phase::Residual) {
                // The true residual, so convergence is judged on b - A x itself.
                for (size_t entry = 0; entry < n; ++entry) {
                    system.residual[entry] = rightHandSides[index][entry] - work[entry];
                }
                system.phase = Phase::Check;
                continue;
            }
            const size_t k = system.k;
            auto& basis = system.basis;
            auto& cosines = system.cosines;
            auto& sines = system.sines;
            auto& g = system.g;
            std::vector<Complex> column(k + 2, 0.0);
            for (size_t i = 0; i <= k; ++i) {  // modified Gram-Schmidt, in real arithmetic with four partial sums
                const double* b = reinterpret_cast<const double*>(basis[i].data());
                double* w = reinterpret_cast<double*>(work.data());
                double partialReal[4] = {};
                double partialImaginary[4] = {};
                size_t entry = 0;
                for (; entry + 4 <= n; entry += 4) {
                    for (size_t lane = 0; lane < 4; ++lane) {
                        const double br = b[2 * (entry + lane)], bi = b[2 * (entry + lane) + 1];
                        const double wr = w[2 * (entry + lane)], wi = w[2 * (entry + lane) + 1];
                        partialReal[lane] += br * wr + bi * wi;
                        partialImaginary[lane] += br * wi - bi * wr;
                    }
                }
                double dotReal = (partialReal[0] + partialReal[1]) + (partialReal[2] + partialReal[3]);
                double dotImaginary = (partialImaginary[0] + partialImaginary[1]) + (partialImaginary[2] + partialImaginary[3]);
                for (; entry < n; ++entry) {
                    const double br = b[2 * entry], bi = b[2 * entry + 1], wr = w[2 * entry], wi = w[2 * entry + 1];
                    dotReal += br * wr + bi * wi;
                    dotImaginary += br * wi - bi * wr;
                }
                column[i] = Complex(dotReal, dotImaginary);
                for (entry = 0; entry < n; ++entry) {
                    const double br = b[2 * entry], bi = b[2 * entry + 1];
                    w[2 * entry] -= dotReal * br - dotImaginary * bi;
                    w[2 * entry + 1] -= dotReal * bi + dotImaginary * br;
                }
            }
            const double nextNorm = norm(work);
            if (!std::isfinite(nextNorm)) {
                // A NaN would pass "nextNorm != 0" but not "nextNorm > 0" below: the next step would read a basis vector
                // that was never stored.
                throw NaNResultException("GMRES: the product with the operator is not finite");
            }
            column[k + 1] = nextNorm;
            // Apply the previous rotations, then make this one.
            for (size_t i = 0; i < k; ++i) {
                const Complex top = std::conj(cosines[i]) * column[i] + std::conj(sines[i]) * column[i + 1];
                const Complex bottom = -sines[i] * column[i] + cosines[i] * column[i + 1];
                column[i] = top;
                column[i + 1] = bottom;
            }
            const double magnitude = std::sqrt(std::norm(column[k]) + std::norm(column[k + 1]));
            if (magnitude == 0) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "GMRES: breakdown (the system is singular)");
            }
            const Complex cosine = column[k] / magnitude;
            const Complex sine = column[k + 1] / magnitude;
            cosines.push_back(cosine);
            sines.push_back(sine);
            column[k] = magnitude;
            column[k + 1] = 0;
            g.push_back(-sine * g[k]);
            g[k] = std::conj(cosine) * g[k];
            system.hessenberg.push_back(std::move(column));
            const bool converged = std::abs(g[k + 1]) <= tolerance * system.rightHandSideNorm;
            if (nextNorm > 0 && !converged) {
                basis.push_back(work);
                for (auto& value : basis.back()) {
                    value /= nextNorm;
                }
            }
            ++system.k;
            ++system.done;
            if (!converged && nextNorm != 0 && system.k < restart && system.done < maximumIterations) {
                continue;  // the next Arnoldi step
            }
            // End of the cycle: back substitution for y, then x += M^-1 (V y).
            const size_t steps = system.k;
            std::vector<Complex> y(steps, 0.0);
            for (size_t i = steps; i-- > 0;) {
                Complex sum = g[i];
                for (size_t j = i + 1; j < steps; ++j) {
                    sum -= system.hessenberg[j][i] * y[j];
                }
                y[i] = sum / system.hessenberg[i][i];
            }
            std::fill(work.begin(), work.end(), Complex(0));
            for (size_t i = 0; i < steps; ++i) {
                for (size_t entry = 0; entry < n; ++entry) {
                    work[entry] += y[i] * basis[i][entry];
                }
            }
            precondition[index](work, system.preconditioned);
            for (size_t entry = 0; entry < n; ++entry) {
                system.solution[entry] += system.preconditioned[entry];
            }
            system.phase = Phase::Residual;
        }
    }
    if (iterations) {
        iterations->resize(count);
        for (size_t index = 0; index < count; ++index) {
            (*iterations)[index] = systems[index].done;
        }
    }
    std::vector<std::vector<Complex>> solutions(count);
    for (size_t index = 0; index < count; ++index) {
        solutions[index] = std::move(systems[index].solution);
    }
    return solutions;
}

} // namespace OpenMagnetics
