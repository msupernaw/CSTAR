#include <cstar/growth.hpp>
#include <fstream>
#include <sstream>
#include <iostream>
#include <limits>
#include <algorithm>
#include <cstdlib>

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    std::ifstream input(argv[1]);
    if (!input) return 1;
    std::string line;
    std::getline(input, line);
    int count = 0;
    while (std::getline(input, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        std::string fields[5];
        for (auto& field : fields) if (!(row >> field)) return 1;
        // strtod preserves valid subnormals even when errno reports underflow.
        double linf = std::strtod(fields[0].c_str(),nullptr);
        double k = std::strtod(fields[1].c_str(),nullptr);
        double t0 = std::strtod(fields[2].c_str(),nullptr);
        double age = std::strtod(fields[3].c_str(),nullptr);
        double expected = std::strtod(fields[4].c_str(),nullptr);
        double actual = cstar::growth::von_bertalanffy(linf, k, t0, age);
        if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-12 + 1e-12 * std::abs(expected)) return 1;
        ++count;
    }
    for (double invalid : {-1.0, 0.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        try { cstar::growth::von_bertalanffy(invalid, 1, 0, 1); return 1; }
        catch (const std::invalid_argument&) {}
    }
    for (auto values : {std::pair<double, double>{-1, 1}, {1, -1}}) {
        try { cstar::growth::von_bertalanffy(100, values.first, 0, values.second); return 1; }
        catch (const std::invalid_argument&) {}
    }
    double previous = 0;
    for (int age = 0; age < 100; ++age) {
        double value = cstar::growth::von_bertalanffy(100, 0.2, 0, age);
        if (value < previous || value > 100) return 1;
        previous = value;
    }
    if (count == 0) return 1;
    std::cout << count << " shared cases passed\n";
}
