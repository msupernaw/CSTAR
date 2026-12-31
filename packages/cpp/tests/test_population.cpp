#include <cstar/population.hpp>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <functional>
#include <map>
#include <iostream>
#include <string>

using namespace cstar::population;
void check(bool condition) {if (!condition) throw std::runtime_error("Population check failed");}
void close(double actual,double expected,double atol=1e-323) {
    check(std::isfinite(actual) && actual >= 0 && std::abs(actual-expected) <= atol+1e-12*std::abs(expected));
}
void close(const Vector& actual,const Vector& expected,double atol=1e-323) {
    check(actual.size() == expected.size());for (std::size_t i=0;i<actual.size();++i) close(actual[i],expected[i],atol);
}
std::vector<std::string> split(const std::string& text,char delimiter) {
    std::vector<std::string> result;std::istringstream row(text);std::string cell;
    while (std::getline(row,cell,delimiter)) result.push_back(cell);
    return result;
}
Vector vector(std::string text) {
    if (text.empty() || text == "~") return {};
    std::replace(text.begin(),text.end(),';','|');Vector values;
    for (const auto& cell : split(text,'|')) values.push_back(std::strtod(cell.c_str(),nullptr));
    return values;
}
Matrix matrix(const std::string& text) {
    if (text == "~") return {};
    Matrix values;for (const auto& row : split(text,';')) values.push_back(vector(row));return values;
}
Vector flatten(const Matrix& values) {
    Vector result;for (const auto& row : values) result.insert(result.end(),row.begin(),row.end());return result;
}
std::map<std::string,Vector> fields(const AnnualPopulationResult& r) {
    return {{"numbers_at_start",r.numbers_at_start},{"total_mortality",r.total_mortality},{"survivors",r.survivors},
        {"natural_deaths",r.natural_deaths},{"catch_numbers",flatten(r.catch_numbers)},{"catch_biomass",flatten(r.catch_biomass)},
        {"total_catch_numbers",{r.total_catch_numbers}},{"total_catch_biomass",{r.total_catch_biomass}},
        {"biomass_start",{r.biomass_start}},{"spawning_biomass",{r.spawning_biomass}},
        {"terminal_outflow",{r.terminal_outflow}},{"numbers_next",r.numbers_next},{"recruitment",{r.recruitment}}};
}
int main(int argc,char** argv) {
    if (argc != 2) return 1;
    const std::map<std::string,std::function<double(const Vector&)>> functions={
        {"survivors_at_time",[](const Vector& v){check(v.size() == 3);return survivors_at_time(v[0],v[1],v[2]);}},
        {"baranov_catch_numbers",[](const Vector& v){check(v.size() == 4);return baranov_catch_numbers(v[0],v[1],v[2],v[3]);}},
        {"baranov_catch_biomass",[](const Vector& v){check(v.size() == 5);return baranov_catch_biomass(v[0],v[1],v[2],v[3],v[4]);}}
    };
    for (const std::string filename : {"population.csv","population_invalid.csv"}) {
        std::ifstream input(std::string(argv[1])+"/"+filename);check(input.good());
        std::string line;std::getline(input,line);int count=0;
        while (std::getline(input,line)) {
            auto cells=split(line,',');check(cells.size() == 7);Vector args;
            for (int i=1;i<=5;++i) if (!cells[i].empty()) args.push_back(std::strtod(cells[i].c_str(),nullptr));
            const auto& fn=functions.at(cells[0]);
            if (filename == "population_invalid.csv") {
                bool rejected=false;try {fn(args);} catch (const std::invalid_argument&) {rejected=true;}check(rejected);
            } else {
                try {close(fn(args),std::strtod(cells[6].c_str(),nullptr));}
                catch (...) {std::cerr << "Failed: " << cells[0] << " row " << count+1 << '\n';throw;}
            }
            ++count;
        }
        check(count>0);std::cout << count << ' ' << filename << " cases passed\n";
    }
    std::map<std::string,PopulationProjection> projections;
    std::ifstream input(std::string(argv[1])+"/population_scenarios.csv");check(input.good());
    std::string line;std::getline(input,line);
    while (std::getline(input,line)) {
        auto cells=split(line,',');check(cells.size() == 10);
        auto n=vector(cells[1]),m=vector(cells[2]),w=vector(cells[4]),mat=vector(cells[5]),r=vector(cells[6]);
        auto f=matrix(cells[3]);
        auto result=project_population(n,m,f,w,mat,r,std::strtod(cells[7].c_str(),nullptr),std::strtod(cells[8].c_str(),nullptr),cells[9] == "1");
        check(result.numbers.size() == r.size()+1 && result.years.size() == r.size());
        for (const auto& row : result.numbers) check(row.size() == n.size());
        for (std::size_t y=0;y<r.size();++y) {
            const auto& step=result.years[y];
            check(step.catch_numbers.size() == f.size() && step.catch_biomass.size() == f.size());
            for (const auto& row : step.catch_numbers) check(row.size() == n.size());
            for (const auto& row : step.catch_biomass) check(row.size() == n.size());
            double combined=0,weighted=0;
            for (std::size_t a=0;a<n.size();++a) {
                double catch_sum=0,f_sum=0;
                for (std::size_t j=0;j<f.size();++j) {catch_sum+=step.catch_numbers[j][a];f_sum+=f[j][a];weighted+=step.catch_numbers[j][a]*w[a];}
                close(step.survivors[a]+step.natural_deaths[a]+catch_sum,step.numbers_at_start[a],1e-12);
                combined+=baranov_catch_numbers(step.numbers_at_start[a],f_sum,step.total_mortality[a],1);
            }
            close(step.total_catch_numbers,combined,1e-12);close(step.total_catch_biomass,weighted,1e-12);
            close(cstar::population::detail::sum(step.numbers_next)+step.terminal_outflow,
                  cstar::population::detail::sum(step.survivors)+r[y],1e-12);
        }
        close(n,vector(cells[1]));projections.emplace(cells[0],result);
    }
    std::ifstream expected(std::string(argv[1])+"/population_expected.csv");check(expected.good());std::getline(expected,line);int count=0;
    while (std::getline(expected,line)) {
        auto cells=split(line,',');check(cells.size() == 4);int year=std::stoi(cells[1]);
        const auto& result=projections.at(cells[0]);
        auto actual=year == -1 ? flatten(result.numbers) : fields(result.years.at(static_cast<std::size_t>(year))).at(cells[2]);
        try {close(actual,vector(cells[3]));}
        catch (...) {std::cerr << "Failed: " << cells[0] << ' ' << year << ' ' << cells[2] << '\n';throw;}
        ++count;
    }
    check(count>0);std::cout << count << " projection output checks passed\n";
    for (double n : {0.0,100.0,1e6}) for (double m : {0.0,.2,1.0})
    for (const Vector f : {Vector{},Vector{0,0},Vector{.1,.2}}) for (double dt : {0.0,.1,1.0,5.0}) {
        auto part=mortality_partition(n,m,f,dt);double catches=0,rates=0;
        for (double x : part.fleet_catch_numbers) catches+=x;for (double x : f) rates+=x;
        close(part.survivors+part.natural_deaths+catches,n,1e-12);
        close(catches,baranov_catch_numbers(n,rates,part.total_mortality,dt),1e-12);
    }
    close(flatten(fishing_mortality_at_age({.1,.2},{{1,0,2},{0,1,2}})),{.1,0,.2,0,.2,.4});
    check(fishing_mortality_at_age({},{}).empty());
    close(baranov_catch_numbers(100,.2,.5,1),baranov_catch_numbers(100,.1,.25,2));
    close(advance_numbers_at_age({80},{std::log(2.0)},10),{50});
    close(advance_numbers_at_age({80},{std::log(2.0)},10,false),{10});
    close(population_biomass({100,50},{1,2}),200);
    close(spawning_biomass({100,50},{1,2},{.5,1},{0,0},0,.5),75);
    close(spawning_biomass({100,50},{1,2},{.5,1},{.2,.4},1),population_biomass({survivors_at_time(100,.2,1),survivors_at_time(50,.4,1)},{.5,2}));
    const double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
    const std::vector<std::function<void()>> invalid={
        []{total_mortality(-1,{});},[]{total_mortality(0,{-1});},[]{total_mortality(1e308,{1e308});},[=]{total_mortality(0,{nan});},
        []{mortality_partition(-1,0,{},1);},[=]{mortality_partition(1,0,{inf},0);},
        []{fishing_mortality_at_age({1},{});},[]{fishing_mortality_at_age({1},{{}});},
        []{fishing_mortality_at_age({1,1},{{1},{1,2}});},[]{fishing_mortality_at_age({1},{{-1}});},[]{fishing_mortality_at_age({1e308},{{1e308}});},
        []{advance_numbers_at_age({},{},0);},[]{advance_numbers_at_age({1},{0,0},0);},[]{advance_numbers_at_age({1},{0},-1);},
        []{advance_numbers_at_age({1e308},{0},1e308);},[]{population_biomass({1},{});},[]{population_biomass({1e308},{1e308});},
        []{spawning_biomass({1},{1},{2},{0},0);},[]{spawning_biomass({1},{1},{1},{0},1.1);},
        []{spawning_biomass({1},{1},{1},{0},0,1.1);},[]{spawning_biomass({1},{1},{1},{-1},0,0);},
        []{annual_population_step({1},{0},{{0,0}},{1},{1},0);},[]{annual_population_step({1},{0},{},{1},{2},0);},
        []{project_population({1},{0},{},{1},{1},{});},[]{project_population({1},{0},{},{1},{1},{0,-1});}
    };
    for (const auto& fn : invalid) {bool rejected=false;try {fn();} catch (const std::invalid_argument&) {rejected=true;}check(rejected);}
    Vector n={100,50};Matrix f={{.1,.2}};auto result=project_population(n,{.1,.1},f,{1,2},{0,1},{10,10});
    check(n == Vector({100,50}) && f == Matrix({{.1,.2}}));
    double value=result.numbers[1][0];result.years[0].numbers_next[0]=999;
    check(result.numbers[1][0] == value && result.years[1].numbers_at_start[0] == value);
}
