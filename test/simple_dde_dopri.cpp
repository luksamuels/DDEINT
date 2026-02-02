#include "../dopri/ddeint_dopri_5.hpp"
#include <iostream>
using namespace std;

double sample_prehistory(double t) {
    return 0.0;
}

void myfunc(size_t n, double t, vector<double>&y, vector<double> &dydt, History<double, double>& hist) {
    dydt[0] = 1.0;
    dydt[1] = 2 * hist.at_time(t-1.0, 0);
}

void run_dde_dopri_basic() {
    function<double(double)> standard_prehistory(sample_prehistory);
    vector<function<double(double)>> prehist_vector(2, standard_prehistory);
    vector<double> init_conds = {0.0, 0.0};
    vector<double> max_delays = {4.0, 5.0};

    DDEint_dopri_5<myfunc> test_dopri(2, max_delays, prehist_vector);

    vector<vector<double>> results = test_dopri.run(0.0, 10.0, init_conds, 0.5, 0.0001, 100, 1e-3, 1e-3, true);
    print_2d<double>(results);
}

int main() {
    cout << "testing a simple case for ddeint_dopri_5" << endl;

    run_dde_dopri_basic();

    return 0;
}