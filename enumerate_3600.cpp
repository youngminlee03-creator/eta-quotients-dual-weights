// Exhaustive supplementary check for N=3600. Input from verify_3600.py.
// The first 18 positions and the next 18 form matched pairs.
// A bit set to 1 means that the denominator is NOT in Z.
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <vector>

using Mask = std::uint32_t;
using Count = std::uint64_t;
using Groups = std::vector<std::vector<Mask>>;
constexpr int pairs = 18;
constexpr Mask all = (Mask(1) << pairs) - 1;

// Keep the bits for the remaining nine denominators as well, so that
// every omitted set is represented uniquely by its two half masks.
void build(const std::vector<int>& weights, int i, int sum, Mask bits, Groups& groups) {
    if (i == int(weights.size())) {
        groups[sum].push_back(bits);
        return;
    }
    build(weights, i+1, sum, bits, groups);
    if (sum+weights[i] < int(groups.size()))
        build(weights, i+1, sum+weights[i], bits | (Mask(1) << i), groups);
}

int main() {
    const auto start = std::chrono::steady_clock::now();
    int cases;
    if (!(std::cin >> cases) || cases != 63) return 1;
    Count total = 0, passed = 0;
    for (int i=1; i<=cases; ++i) {
        int excess = -1440;
        std::array<int,45> w;
        for (int& x : w) {
            if (!(std::cin >> x) || x <= 0) return 2;
            excess += x;
        }
        if (excess <= 0 || excess > 288) return 3;
        std::vector<int> a(w.begin(), w.begin()+18), b(w.begin()+18, w.begin()+36);
        a.insert(a.end(), w.begin()+36, w.begin()+40);
        b.insert(b.end(), w.begin()+40, w.end());
        Groups left(excess+1), right(excess+1);
        build(a,0,0,0,left);
        build(b,0,0,0,right);
        // Inspect every matching combination, even if all previous ones
        // have failed. Bucket by the exact set of violated pair constraints.
        std::vector<Count> histogram(all+1,0);
        for (int h=0; h<=excess; ++h) {
            const auto& rhs = right[excess-h];
            for (Mask x : left[h])
                for (Mask y : rhs)
                    ++histogram[all & ~(x | y)];
        }
        Count num = 0;
        for (Count v : histogram) num += v;
        std::cout << i << ' ' << num << ' ' << histogram[0] << '\n';
        total += num;
        passed += histogram[0];
    }
    const auto seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now()-start).count();
    std::cout << "total " << total << ' ' << passed << '\n';
    std::cout << "seconds " << seconds << '\n';
    return passed == 0 ? 0 : 4;
}
