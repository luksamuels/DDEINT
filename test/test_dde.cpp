#include "../dopri/ddeint_dopri_5.hpp"
#include "test_dde.hpp"

using namespace std;

double zero_prehistory(double t) {
    return 0.0;
}

double one_prehistory(double t) {
    return 1.0;
}

void myfunc(size_t n, double t, vector<double> &y, vector<double> &dydt, History<double,double>& hist) {
    dydt[0] = 2*hist.at_time(t-1.0, 2);
    if (t-1 > 0) {
        dydt[1] = 2*(t-1);
    } else {
        dydt[1] = 0;
    }
    dydt[2] = 1;
}

void myfunc2(size_t n, double t, vector<double> &y, vector<double> &dydt, History<double,double>& hist) {
    dydt[0] = -1*hist.at_time(t-0.5, 0);
    dydt[1] = -1*hist.at_time(t-1.0, 1);
    dydt[2] = -1*hist.at_time(t-1.5, 2);
    dydt[3] = -1*hist.at_time(t-2.0, 3);
}


int main() {
    cout << "---------------------------------" << endl;
    cout << "Testing function:" << endl;
    cout << "dydt[0] = 2*hist.at_time(t-1.0, 1)" << endl;
    cout << "dydt[1] = 1" << endl;
    cout << endl;
    test_dopri_5<myfunc>(3, {0.0, 0.0, 1.0}, {zero_prehistory, zero_prehistory, zero_prehistory}, 0, 10, {0.0, 0.0, 0.0});
    cout << "---------------------------------\n\n" << endl;

    cout << "---------------------------------" << endl;
    cout << "Testing function: " << endl;
    cout << "dydt[0] = -1*hist.at_time(t-1.0, 0)" << endl;
    cout << endl;
    test_dopri_5<myfunc2>(4, {0.5, 1.0, 1.5, 2.0}, vector<function<double(double)>>(4, one_prehistory), 0, 10, vector<double>(4, 1.0));
    cout << "---------------------------------" << endl;


    return 0;

}