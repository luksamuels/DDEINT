#include "../dopri/ddeint_dopri_5.hpp"


void lorenz(size_t n, double t, std::vector<double> &y, std::vector<double> &dydt, History<double,double>& hist) {
    double sigma = 10;
    double beta = 8 / 3;
    double rho = 28;

    dydt[0] = sigma * (y[1]-y[0]);
    dydt[1] = y[0] * (rho - y[2]) - y[1];
    dydt[2] = (y[0] * y[1]) - (beta * y[2]);
}

void et_tsqr_sint(size_t n, double t, std::vector<double> &y, std::vector<double> &dydt, History<double,double>& hist) {
    dydt[0] = std::exp(t);  // derivative of e^t = e^t
    dydt[1] = 2 * t;        // derivative of x^2 = 2x
    dydt[2] = cos(t);       // derivative of sin(t) is cos(t)
}

int main() {
    
    double (*dummy_prehist)(double);
    std::vector<std::function<double(double)>> no_prehist(3, dummy_prehist);
    DDEint_dopri_5<lorenz> test_lorenz (3, std::vector<double>(3, 0), no_prehist);

    std::vector<std::vector<double>> lorenz_out = test_lorenz.run(0, 10, {-8, 8, 27}, 0.005, 0.0005, 50000, 1e-3, 1e-3, true);

    print_2d(lorenz_out);

    DDEint_dopri_5<et_tsqr_sint> test_miscfunc (3, std::vector<double>(3, 0.0), no_prehist);
    std::vector<std::vector<double>> miscfunc_out = test_miscfunc.run(0, 10, {1.0, 0.0, 0.0}, 0.005, 0.00005, 5000, 1e-4, 1e-4, false);
    print_2d(miscfunc_out);
    return 0;
}