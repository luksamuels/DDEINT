#include "../base/ode.hpp"

// works but is really bleeding for some optimization. 
// Or not since this is mainly going to be used for testing against.
void DDEint::rk4_single_step(double h)
{
    // aliases for rk4 method - can be removed for optimization purposes
    vector<double> &k1 = m_work[0]; // holds final rk4 calculation at end of function.
    vector<double> &k2 = m_work[1];
    vector<double> &k3 = m_work[2];
    vector<double> &k4 = m_work[3];
    vector<double> &k5 = m_work[4];
    vector<double> &k6 = m_work[5];
    vector<double> &t1 = m_work[6];
    vector<double> &t2 = m_work[7];
    vector<double> &t3 = m_work[8];
    vector<double> &t4 = m_work[9];
    vector<double> &t5 = m_work[10];

    /* 4th order runge-kutta scheme:

    y1 = y0 + (h/6)(k1 + 2*k2 + 2*k3 + k4)
    where
    k1 = f(t, y)
    k2 = f(t+(h/2), y0 + k1*(h/2))
    k3 = f(t+(h/2), y0 + k2*(h/2))
    k4 = f(t+h, y0 + k3*h)
    */

    // for each runge-kutta substep, the value of k is calculated then adjusted for calculation of later ks.
    function_eval(m_t, m_y, k1);
    rk4_adjust_k(k1, m_y, (h/2), t1); // t1 now holds y + (h/2)*k1
    function_eval(m_t + (h/2), t1, k2);
    rk4_adjust_k(k2, m_y, (h/2), t2); // t2 holds y + (h/2)*k2
    function_eval(m_t + (h/2), t3, k3);
    rk4_adjust_k(k3, m_y, h, t3); // t3 = y + h*k3
    function_eval(m_t + h, t3, k4);

    /* estimate error with 5th-order runge-kutta scheme:

    y1 = y0 + (h/336)(14k1 + 35k4 + 162k5 + 125k6)
    where:
    k1 = f(t, y)
    k2 = f(t+(h/2), y0 + k1*(h/2))
    k3 = f(t+(h/2), y0 + k2*(h/2))
    k4 = f(t+h, y0 + k3*h)
    k5 = f(t+(2h/3), y0 + (7k1 + 10k2 + k4)*(h/27))
    k6 = f(t+(2h/10), y0 + (28k1 - 125k2 + 546k3 + 54k4 - 378k5)*(h/625))
    */

   // todo: add error estimation with rk5

    scalar_mult(k2, 2);
    scalar_mult(k3, 2);
    vector_add4(k1, k2, k3, k4);
    scalar_mult(k1, (h/6));
    vector_add(m_y, k1);
    m_t += h;
}

// this function helps reduce the amount of times new memory is allcoted to make the temporary k and t values.
void DDEint::rk4_adjust_k(vector<double> &source_k, vector<double> &state, double scalar, vector<double> &dest_t)
{
    for(int i = 0; i < source_k.size(); i++) {
        dest_t[i] = source_k[i] * scalar + state[i];
    }
}
        
// returns the populated history matrix
vector<vector<double>> DDEint::run_rk4(double t_initial, double t_final, double h, vector<double> init_cond)
{
    // set initial time, target time, step size
    m_t0 = t_initial;
    m_t = t_initial;
    m_h = h;

    vector<double> work_row (m_num_eq, 0);
    // 11 rows: 4 for f1-f4, 2 for f5-f6, and 5 work rows
    m_work = vector<vector<double>> (11, work_row); // we need 11 vectors for values & intermediates

    // initialize history matrix
    assert(init_cond.size() == m_num_eq);
    int num_steps = int((t_final-t_initial) / h) + 1;
    vector<double> hist_row (m_num_eq + 1);
    m_rk4_output = vector<vector<double>> (num_steps, hist_row); // change to series of ringbuffers later
    m_rk4_output[0][0] = t_initial;
    
    for(int i = 0; i < m_num_eq; i++)
    {
        m_rk4_output[0][i+1] = init_cond[i];
    }
    
    // initialize state to be init condition
    m_y = vector<double> (init_cond);
    m_y1 = vector<double>(m_num_eq);
    
    // run the rk4 integration
    // at the end of each step, y0 holds the new state of y (state being the values of )
    for(int i = 0; i < num_steps - 1; i++)
    {
        rk4_single_step(h);
        m_rk4_output[i+1][0] = m_t;
        for (int j = 0; j < m_num_eq; j++)
        {
            m_rk4_output[i+1][j+1] = m_y[j];
        }
    }

    return(m_rk4_output);
}