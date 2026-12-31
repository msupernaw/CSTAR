#include <cstar/life_history.hpp>
#include <fstream>
#include <sstream>
#include <functional>
#include <map>
#include <iostream>
#include <cstdlib>

using namespace cstar::life_history;
using Args = std::vector<double>;
void check(bool condition) { if (!condition) throw std::runtime_error("Life history check failed"); }
void close(double actual, double expected, double atol=1e-10) {
    check(std::isfinite(actual) && std::abs(actual-expected) <= atol+1e-12*std::abs(expected));
}
int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const std::map<std::string,std::function<double(const Args&)>> functions = {
        {"von_bertalanffy_update", [](const Args& a) { check(a.size() == 4); return von_bertalanffy_update(a[0],a[1],a[2],a[3]); }},
        {"von_bertalanffy_age", [](const Args& a) { check(a.size() == 4); return von_bertalanffy_age(a[0],a[1],a[2],a[3]); }},
        {"von_bertalanffy_rate", [](const Args& a) { check(a.size() == 4); return von_bertalanffy_rate(a[0],a[1],a[2],a[3]); }},
        {"gompertz_growth", [](const Args& a) { check(a.size() == 4); return gompertz_growth(a[0],a[1],a[2],a[3]); }},
        {"logistic_growth", [](const Args& a) { check(a.size() == 4); return logistic_growth(a[0],a[1],a[2],a[3]); }},
        {"richards_growth", [](const Args& a) { check(a.size() == 5); return richards_growth(a[0],a[1],a[2],a[3],a[4]); }},
        {"schnute_growth", [](const Args& a) { check(a.size() == 7); return schnute_growth(a[0],a[1],a[2],a[3],a[4],a[5],a[6]); }},
        {"length_weight", [](const Args& a) { check(a.size() == 3); return length_weight(a[0],a[1],a[2]); }},
        {"weight_length", [](const Args& a) { check(a.size() == 3); return weight_length(a[0],a[1],a[2]); }},
        {"allometric_fecundity", [](const Args& a) { check(a.size() == 3); return allometric_fecundity(a[0],a[1],a[2]); }},
        {"maturity_logistic", [](const Args& a) { check(a.size() == 3); return maturity_logistic(a[0],a[1],a[2]); }},
        {"maturity_logistic95", [](const Args& a) { check(a.size() == 3); return maturity_logistic95(a[0],a[1],a[2]); }},
        {"maturity_knife_edge", [](const Args& a) { check(a.size() == 2); return maturity_knife_edge(a[0],a[1]); }},
        {"mortality_then_tmax", [](const Args& a) { check(a.size() == 1); return mortality_then_tmax(a[0]); }},
        {"mortality_then_growth", [](const Args& a) { check(a.size() == 2); return mortality_then_growth(a[0],a[1]); }},
        {"survival", [](const Args& a) { check(a.size() == 2); return survival(a[0],a[1]); }},
        {"mortality_from_survival", [](const Args& a) { check(a.size() == 2); return mortality_from_survival(a[0],a[1]); }},
        {"longevity_from_mortality", [](const Args& a) { check(a.size() == 2); return longevity_from_mortality(a[0],a[1]); }},
        {"normal_length_probability", [](const Args& a) { check(a.size() == 4); return normal_length_probability(a[0],a[1],a[2],a[3]); }},
        {"lognormal_length_probability", [](const Args& a) { check(a.size() == 4); return lognormal_length_probability(a[0],a[1],a[2],a[3]); }},
    };
    for (const std::string filename : {"life_history.csv", "life_history_invalid.csv"}) {
        std::ifstream input(std::string(argv[1])+"/"+filename);
        check(input.good());
        std::string line; std::getline(input,line);
        int count = 0;
        while (std::getline(input,line)) {
            std::istringstream row(line); std::vector<std::string> cells; std::string cell;
            while (std::getline(row,cell,',')) cells.push_back(cell);
            check(cells.size() == 9);
            Args args;
            for (int i=1; i<=7; ++i) if (!cells[i].empty()) args.push_back(std::strtod(cells[i].c_str(),nullptr));
            const auto& fn = functions.at(cells[0]);
            if (filename == "life_history_invalid.csv") {
                bool rejected = false;
                try { fn(args); } catch (const std::invalid_argument&) { rejected = true; }
                check(rejected);
            } else {
                double atol = cells[0].find("_length_probability") != std::string::npos ? 1e-300 : 1e-12;
                try { close(fn(args),std::strtod(cells[8].c_str(),nullptr),atol); }
                catch (...) { std::cerr << "Failed: " << cells[0] << " row " << count+1 << "\n"; throw; }
            }
            ++count;
        }
        check(count > 0);
        std::cout << count << " " << filename << " cases passed\n";
    }
    for (double age : {0.0,.01,1.0,5.0,20.0}) {
        double size = cstar::growth::von_bertalanffy(100,.2,0,age);
        close(von_bertalanffy_age(100,.2,0,size),age);
        close(von_bertalanffy_update(100,.2,size,1),cstar::growth::von_bertalanffy(100,.2,0,age+1));
        close(weight_length(length_weight(size,.01,3),.01,3),size);
        close(mortality_from_survival(survival(.2,age+1),age+1),.2);
    }
    for (double age : {-10.0,0.0,10.0}) {
        close(richards_growth(100,.2,0,1,age),logistic_growth(100,.2,0,age));
        close(richards_growth(100,.2,0,1e-9,age),gompertz_growth(100,.2,0,age),1e-6);
    }
    for (double b : {-2.0,0.0,1e-12,2.0}) {
        double previous = 10;
        for (int t=0; t<=10; ++t) {
            double length = schnute_growth(10,20,0,10,.2,b,t);
            check(length >= previous && length >= 10 && length <= 20); previous = length;
        }
    }
    const double inf = std::numeric_limits<double>::infinity();
    for (const auto& key : {age_length_key({10,20},{1,2},{-inf,10,20,inf}),
                           age_length_key({10,20},{.2,.5},{0,10,20,inf},"lognormal")}) {
        check(key.size() == 2 && key[0].size() == 3);
        for (const auto& row : key) {
            double sum = 0;
            for (double p : row) { check(p >= 0 && p <= 1); sum += p; }
            close(sum,1);
        }
    }
    check(age_length_key({10},{1},{10,11})[0][0] < .5);
    const std::vector<std::function<void()>> invalid = {
        []{ age_length_key({}, {}, {0,1}); },
        []{ age_length_key({10}, {1,2}, {0,1}); },
        []{ age_length_key({10}, {0}, {0,1}); },
        []{ age_length_key({10}, {1}, {0,2,1}); },
        []{ age_length_key({10}, {1}, {0,0}); },
        []{ age_length_key({10}, {1}, {0,1}, "bad"); },
        []{ age_length_key({10}, {1}, {-1,1}, "lognormal"); }
    };
    for (const auto& fn : invalid) {
        bool rejected = false;
        try { fn(); } catch (const std::invalid_argument&) { rejected = true; }
        check(rejected);
    }
    double previous = 0;
    for (int age=0; age<=10; ++age) {
        double eggs = allometric_fecundity(cstar::growth::von_bertalanffy(100,.2,0,age),2,3)*maturity_logistic95(age,3,6);
        check(eggs >= previous); previous = eggs;
    }
}
