#ifndef DDEINT_I
#define DDEINT_I

#include "ddeint.hpp"

// constructs a ddeint object
template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
DDEint<yfunc>::DDEint(
    size_t num_eq,
    const std::vector<double>& max_delays,
    const std::vector<std::function<double(double)>>& prehistory
    )
    : m_num_eq(num_eq),
        m_max_delays(max_delays),
        m_prehistory(prehistory)
{ };

/** function_eval
 * 
 *  evaluates the function and loads the results into the passed vector.
 *  Most of the time, source will be m_y and dest will be m_y1, but
 *  for many integration schemes, the function must be evaluated multiple
 *  times per step, with the results not always being used for y1.
 * 
 *  Params: 
 *      double t:   The time at which to evaluate y
 *      source:     The current state of y (or a derived state)
 *      dest:       The vector to load the computed values into
*/
template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
void DDEint<yfunc>::function_eval(double t, std::vector<double> &source, std::vector<double> &dest)
{
    yfunc(m_num_eq, t, source, dest, m_history);
    m_num_eval++;
};

template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
double DDEint<yfunc>::calculate_error() {
    double total_error = 0.0;
    for (size_t i = 0; i < this->m_num_eq; i++) {
        // trying out different error estimation technique (taken from dde::dopri_5.c:dopri5_error)
        double sk = (this->m_absolute_tolerance) + (this->m_relative_tolerance * fmax(fabs(this->m_y[i]), fabs(this->m_y1[i])));
        if(sk != 0) {
            total_error += pow((*this->m_error_vector_ptr)[i] / sk, 2); // funky syntax gets around object pointer dereferencing errors
        }
    }
    return sqrt(total_error / this->m_num_eq); 
}

template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
double DDEint<yfunc>::calculate_new_h(double scaling_factor_old, double err) {
    // code taken from dde::dopri.c:515
    double fac11 = pow(err, this->m_step_constant);
    double step_factor_min = 1.0 / this->m_step_factor_min;
    double step_factor_max = 1.0 / this->m_step_factor_max;
    // Lund-stabilisation
    double fac = fac11 / pow(scaling_factor_old, this->m_step_beta);
    fac = fmax(step_factor_max,
                fmin(step_factor_min, fac / this->m_step_factor_safe));
    return (this->m_h / fac);
}

/** populate_output_row
 * 
 *  The output row is an internal state variable. It is regularly
 *  copied into the output queue.
 * 
 *  params:
 *      values: The values to load. Normally y1.
 *  
*/
template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
void DDEint<yfunc>::populate_output_row(std::vector<double> &values)
{
    m_output_row[0] = m_t;
    for(int i = 0; i < m_num_eq; i++) {
        m_output_row[i+1] = values[i]; // in dopri_5 we put final eval in k2
    }
    m_output.push(m_output_row);
};


/** run
 * 
 *  Dummy function for different integration implementations' run() method.
 *  This version just throws a notImplementedError.
*/
template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
std::vector<std::vector<double>> DDEint<yfunc>::run(
    double t_initial,
    double t_final,
    std::vector<double>& init_cond,
    double initial_h,
    double min_h, 
    int max_steps,
    double absolute_tolerance,
    double relative_tolerance,
    bool verbose
    ) 
{
        throw NotImplementedError();
};


#endif



