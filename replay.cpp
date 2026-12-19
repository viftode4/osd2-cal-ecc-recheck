#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Word = unsigned __int128;

struct Code {
    int length;
    std::vector<Word> checks;
    std::vector<Word> generator;
};

bool bit(Word word, int index) { return (word >> index) & 1; }

int weight(Word word) {
    return std::popcount(uint64_t(word)) + std::popcount(uint64_t(word >> 64));
}

std::vector<int> reduce(std::vector<Word>& rows, const std::vector<int>& order) {
    std::vector<int> pivots;
    for (int column : order) {
        size_t next = pivots.size();
        if (next == rows.size()) break;
        size_t source = next;
        while (source < rows.size() && !bit(rows[source], column)) ++source;
        if (source == rows.size()) continue;
        std::swap(rows[next], rows[source]);
        for (size_t j = 0; j < rows.size(); ++j) {
            if (j != next && bit(rows[j], column)) rows[j] ^= rows[next];
        }
        pivots.push_back(column);
    }
    return pivots;
}

Code read_code(const char* path) {
    std::ifstream input(path);
    int n, k;
    if (!(input >> n >> k) || n < 4 || n > 128 || k < 3 || k >= n)
        throw std::runtime_error("invalid code dimensions");
    Code code{n, {}, {}};
    std::string hex;
    while (input >> hex) {
        if (hex.size() > 32) throw std::runtime_error("invalid mask");
        Word row = 0;
        for (char digit : hex) row = (row << 4) | std::stoul(std::string(1, digit), nullptr, 16);
        code.checks.push_back(row);
    }
    auto rows = code.checks;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    auto pivots = reduce(rows, order);
    if (pivots.size() != size_t(n-k)) throw std::runtime_error("rank disagrees with dimensions");
    for (int i = 0; i < n; ++i) {
        if (std::binary_search(pivots.begin(), pivots.end(), i)) continue;
        Word word = Word(1) << i;
        for (size_t j = 0; j < pivots.size(); ++j) {
            if (bit(rows[j], i)) word |= Word(1) << pivots[j];
        }
        for (Word check : code.checks)
            if (weight(word & check) % 2) throw std::logic_error("invalid generator");
        code.generator.push_back(word);
    }
    return code;
}

struct Search {
    static constexpr double guard = 1e-10;
    std::array<std::array<double, 16>, 32> costs{};
    Word hard = 0;
    Word best = 0;
    double incumbent = INFINITY;
    std::vector<Word> basis;
    std::vector<double> ascending;
    int nibbles;
    int visited = 0;

    Search(const Code& code, const std::vector<double>& channel) : basis(code.generator) {
        std::vector<int> order(code.length);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return std::abs(channel[a]) > std::abs(channel[b]);
        });
        auto pivots = reduce(basis, order);
        if (pivots.size() != basis.size()) throw std::logic_error("basis rank");
        for (int i = 0; i < code.length; ++i) {
            if (channel[i] < 0) hard |= Word(1) << i;
            int shift = i % 4;
            for (int mask = 1; mask < 16; ++mask) {
                if ((mask >> shift) & 1) costs[i/4][mask] += std::abs(channel[i]);
            }
        }
        nibbles = (code.length + 3) / 4;
        Word center = 0;
        for (size_t j = 0; j < basis.size(); ++j) {
            if (bit(hard, pivots[j])) center ^= basis[j];
        }
        for (auto i = pivots.rbegin(); i != pivots.rend(); ++i)
            ascending.push_back(std::abs(channel[*i]));
        std::reverse(basis.begin(), basis.end());
        evaluate(center);
        for (size_t i = 0; i < basis.size(); ++i) {
            if (ascending[i] > incumbent + guard) break;
            Word single = center ^ basis[i];
            evaluate(single);
            for (size_t j = i + 1; j < basis.size(); ++j) {
                if (ascending[i] + ascending[j] > incumbent + guard) break;
                evaluate(single ^ basis[j]);
            }
        }
        base = center;
    }

    double cost(Word word) const {
        Word difference = word ^ hard;
        double total = 0;
        for (int i = 0; i < nibbles; ++i) {
            total += costs[i][unsigned(difference & 15)];
            difference >>= 4;
        }
        return total;
    }

    void evaluate(Word word) {
        double value = cost(word);
        if (value < incumbent) {
            incumbent = value;
            best = word;
        }
    }

    bool elementary_certificate() const {
        return ascending[0] + ascending[1] + ascending[2] > incumbent + guard;
    }

    bool continue_search(int cap) { return extend(base, 0, 0, 0.0, cap); }

private:
    Word base;
    bool extend(Word word, int start, int depth, double fixed, int cap) {
        int needed = std::max(0, 3 - depth);
        if (start + needed > int(basis.size())) return true;
        double lower = fixed;
        for (int j = 0; j < needed; ++j) lower += ascending[start+j];
        if (lower > incumbent + guard) return true;
        if (depth >= 3) {
            if (visited >= cap) return false;
            ++visited;
            evaluate(word);
        }
        for (int i = start; i < int(basis.size()); ++i) {
            double next = fixed + ascending[i];
            if (next > incumbent + guard) break;
            if (!extend(word ^ basis[i], i + 1, depth + 1, next, cap)) return false;
        }
        return true;
    }
};

double oracle(const Code& code, const std::vector<double>& channel) {
    if (code.generator.size() > 16) throw std::runtime_error("oracle requires k <= 16");
    double best = INFINITY;
    Word word = 0;
    for (unsigned i = 0; i < (1u << code.generator.size()); ++i) {
        if (i) word ^= code.generator[std::countr_zero(i)];
        double cost = 0;
        for (int j = 0; j < code.length; ++j) {
            if (bit(word, j) != (channel[j] < 0)) cost += std::abs(channel[j]);
        }
        best = std::min(best, cost);
    }
    return best;
}

struct Counts {
    long frame_errors = 0, bit_errors = 0, certified = 0, certified_errors = 0, missed = 0;
    double cpu = 0;
    void add(Word word, bool proof, double value, double truth_cost) {
        frame_errors += word != 0;
        bit_errors += weight(word);
        certified += proof;
        certified_errors += proof && word != 0;
        missed += truth_cost < value - Search::guard;
    }
};

int main(int argc, char** argv) {
    if (argc != 7) throw std::runtime_error("usage: replay MATRIX DB FRAMES SEED CAP ORACLE_FRAMES");
    auto code = read_code(argv[1]);
    const double db = std::stod(argv[2]);
    const long frames = std::stol(argv[3]);
    const auto seed = std::stoull(argv[4]);
    const int cap = std::stoi(argv[5]);
    const long oracle_frames = std::stol(argv[6]);
    if (frames < 1 || cap < 0 || oracle_frames < 0 || oracle_frames > frames)
        throw std::runtime_error("invalid frame or cap count");
    const double rate = double(code.generator.size()) / code.length;
    const double sigma = 1 / std::sqrt(2 * rate * std::pow(10, db / 10));
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> noise(0, sigma);
    std::vector<double> channel(code.length);
    Counts osd, bounded;
    long visited = 0;
    for (long f = 0; f < frames; ++f) {
        for (double& value : channel) value = 1 + noise(rng);
        const auto start = std::clock();
        Search search(code, channel);
        const bool cheap = search.elementary_certificate();
        const auto prefix = std::clock();
        const Word osd_word = search.best;
        const double osd_cost = search.incumbent;
        const bool certified = cheap || search.continue_search(cap);
        const auto finish = std::clock();
        const double truth = search.cost(0);
        osd.cpu += double(prefix - start) / CLOCKS_PER_SEC;
        bounded.cpu += double(finish - start) / CLOCKS_PER_SEC;
        osd.add(osd_word, cheap, osd_cost, truth);
        bounded.add(search.best, certified, search.incumbent, truth);
        visited += search.visited;
        if ((cheap || certified) && truth < search.incumbent - Search::guard)
            throw std::logic_error("certified word loses to transmitted word");
        if (f < oracle_frames) {
            const double optimum = oracle(code, channel);
            Search complete(code, channel);
            if ((cheap && std::abs(osd_cost - optimum) > Search::guard)
                || (certified && std::abs(search.incumbent - optimum) > Search::guard)
                || !complete.continue_search(1 << code.generator.size())
                || std::abs(complete.incumbent - optimum) > Search::guard)
                throw std::logic_error("certificate disagrees with exhaustive ML");
        }
    }
    std::cout << std::setprecision(9) << code.length << ',' << code.generator.size() << ','
              << db << ',' << frames << ',' << seed << ',' << cap << ',' << oracle_frames << ',' << visited;
    for (const Counts& count : {osd, bounded})
        std::cout << ',' << count.frame_errors << ',' << count.bit_errors << ',' << count.certified
                  << ',' << count.certified_errors << ',' << count.missed << ',' << count.cpu;
    std::cout << '\n';
}
