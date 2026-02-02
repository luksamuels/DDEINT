#include "../base/ddeint.hpp"
#include <vector>
#include <functional>
#include <cassert>

using namespace std;

void foo(size_t n, double t, vector<double>& y, vector<double>& dydt, History<double,double>&) {
    dydt[0] = y[0] + 1.0;
    dydt[1] = y[1] - 1.0;
}

double foo_prehistory(double t) {
    return t*2;
}

int main() {
    vector<double> max_delays = { 3.0, 5.0 };
    //double (*prehist_ptr)(double) = foo_prehistory;
    vector<function<double(double)>> prehist_array(2, foo_prehistory);

    DDEint<foo> test1(2, max_delays, prehist_array);
    

    try {
        test1.run(0.0, 3.0, max_delays, 0.05, 0.005, 5000, 1e-4, false);
    } catch (NotImplementedError) {
        cout << "that worked" << endl;
    }

}