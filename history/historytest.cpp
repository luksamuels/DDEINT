#include "history.hpp"
#include <iostream>

using namespace std;

double prehistory(double t ) {
    return (t);
}

void testma() {

    cout << "testma" << endl;

    size_t n = 1;
    double t0 = 0.0;
    std::vector<double> max_delays = { 3.0 };
    std::vector<double> init_cond = { 0.0};
    std::function<double(double)> single_prehist(prehistory);
    std::vector<std::function<double(double)>> prehist_vec(1, single_prehist);

    History<double, double> hist(1, 0.0, max_delays, init_cond, prehist_vec);

    std::vector<double> y = {1};
    std::vector<double> y1 = {2};
    std::vector<double> k1 = {1.5};
    std::vector<double> k2 = {2.5};
    std::vector<double> dens = {3.1};

    cout << "saving" << endl;
    hist.save(0.0, 1.0, y, y1, k1, k2, dens);
    hist.save(1.0, 1.0, y, y1, k1, k2, dens);

    std::cout << hist.at_time(0.0, 0) << endl;
    std::cout << hist.at_time(1.0, 0) << endl;
    std::cout << hist.at_time(1.5, 0) << endl;
}

int main() {
    std::cout << "hello world" << std::endl;

    size_t n = 4;
    double t0 = 0.0;
    std::vector<double> max_delays = { 1.0, 5.0, 2.0, 23.0 };
    std::vector<double> init_cond = { 0.0, 0.0, 0.0, 0.0};
    std::function<double(double)> single_prehist(prehistory);
    std::vector<std::function<double(double)>> prehist_vec(4, single_prehist);

    History<double, double> hist(4, 0.0, max_delays, init_cond, prehist_vec);

    testma();
}