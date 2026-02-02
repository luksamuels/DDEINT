#include "../base/ode.hpp"
#include "../utils/vectorops.hpp"

void x_sqr(size_t n, double t, vector<double> &y, vector<double> &dydt, History<double,double>& hist)
{
    dydt[0] = pow(t, 2);
}

void lorenz(size_t n, double t, vector<double> &y, vector<double> &dydt, History<double,double>& hist) {
    double sigma = 10;
    double beta = 8 / 3;
    double rho = 28;

    dydt[0] = sigma * (y[1]-y[0]);
    dydt[1] = y[0] * (rho - y[2]) - y[1];
    dydt[2] = (y[0] * y[1]) - (beta * y[2]);
}

// example from university of utah: https://www.math.utah.edu/~gustafso/2250systems-de.pdf
void utah_brine_tank(size_t n, double t, vector<double> &y, vector<double> &dydt, History<double,double>&)
{
    dydt[0] = -(1/2)*y[0];
    dydt[1] = (1/2)*y[0] - (1/4) * y[1];
    dydt[2] = (1/4)*y[1] - (1/6);
}

double generic_prehistory(double t) {
    return (t*2);
}

int main()
{
    cout << ("hello world") << std::endl;
    
    function<void(size_t, double, vector<double>&, vector<double>&, History<double,double>&)> func(x_sqr);
    ODEint dtest(1, func);
    vector<double> init = {0.0};
    vector<double> test_max_delays = {4.0};
    function<double(double)> test_prehist = generic_prehistory;
    vector<function<double(double)>> prehist_vec(1, generic_prehistory);
    vector<vector<double>> out = dtest.run_dopri5(0, 10, init, test_max_delays, prehist_vec, 0.05, 0.001, 5000, 1, true);
    print_2d(out);

    // function<void(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)> lorenzfunc(lorenz);
    // ODEint lorenztest(3, lorenzfunc);
    // vector<double> lorenzinit = {-8, 8, 27};
    // // vector<vector<double>> lorenzout = lorenztest.run_dopri5(0, 4, 0.01, lorenzinit, 1400, true);
    // // print_2d(lorenzout);
    // vector<vector<double>> lorenzout = lorenztest.run_dopri5(0, 10, lorenzinit, 0.05, 0.001, 5000, 1e-2, false);
    // print_2d(lorenzout);
    // // lorenzout = lorenztest.run_rk4(0, 10, 0.01, lorenzinit);
    // // print_2d(lorenzout);
    
}