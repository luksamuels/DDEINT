#include "../dopri/ddeint_dopri_5.hpp"

using namespace std;

template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
void test_dopri_5 (size_t n, 
                    const vector<double>& max_delays,
                    const vector<function<double(double)>>& prehistories,
                    double t0, 
                    double tf, 
                    const vector<double>& init_conds) 
{
    vector<double> nonconst(init_conds);
    DDEint_dopri_5<yfunc> test_integrator(n, max_delays, prehistories);
    vector<vector<double>> test_output = test_integrator.run(t0, tf, nonconst, 0.005, 0.00005, 10000, 1e-4, 1e-4, false);
    print_2d(test_output);
    print_as_arrays(test_output)
}

void print_as_arrays(vector<vector<double>>& vec) {
    for(int i = 0; i < vec[0].size(); i++) {
        cout << "[";
        cout << vec[0][i];
        for(int j = 0; j < vec.size(); j++) {
            cout << ", ";
            cout << vec[j][i];
        }
        cout << "]" << endl;
    }
}