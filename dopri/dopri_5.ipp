#ifndef DOPRI_5_I
#define DOPRI_5_I

#include <vector>
#include <functional>
#include <iomanip>

// constructs a dopri_5 ddeint object. Currently no different than DDEint::DDEint
template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
DDEint_dopri_5<yfunc>::DDEint_dopri_5(
    size_t num_eq, 
    const std::vector<double>& max_delays,
    const std::vector<std::function<double(double)>>& prehistory
    )
    : DDEint<yfunc> { num_eq, max_delays, prehistory }
        
{ };

/** run
 * 
 *  Integrates from t_initial to t_final using the Dormand-Prince method.
 * 
 *  params:
 *      t_initial   double  time at which to start integration
 *      t_final     double  time at which to stop integration. Last 
 *          integration step will always land directly on t_final.
 *      init_conds  std::vector<double> vector of initial states for y
 *      initial_h   double  initial step size. Defaults to 0.05.
 *      min_h       double  h will never drop below this number (not yet implemented)
 *      max_steps   int     maximum number of steps the integrator is allowed to take
 *      error_tolerance double  absolute tolerance for error
 *      verbose     bool    whether or not to display runtime updates about
 *          the state of the integrator
*/
template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
std::vector<std::vector<double>> DDEint_dopri_5<yfunc>::run(
    double t_initial,
    double t_final,
    std::vector<double>& init_conds,
    double initial_h,
    double min_h, 
    int max_steps,
    double absolute_tolerance,
    double relative_tolerance,
    bool verbose
    ) 
{
    // todo: this shouldn't return a copy of a vector
    dopri_5_initialize(
        t_initial, 
        t_final, 
        init_conds,
        initial_h,
        min_h, 
        max_steps,
        verbose,
        absolute_tolerance,
        relative_tolerance
    );

    // there has to be a better way to do this
    double &m_h = this->m_h;
    size_t &m_num_eq = this->m_num_eq;
    double &m_t = this->m_t;
    std::vector<std::vector<double>> &m_work = this->m_work;
    std::vector<double> &m_output_row = this->m_output_row;
    std::queue<std::vector<double>> &m_output = this->m_output;
    std::vector<double> &m_y = this->m_y;
    std::vector<double> &m_y1 = this->m_y1;
    bool &m_verbose = this->m_verbose;

    // initialize other runtime variables
    double scaling_factor_old = 1e-4; // h's scaling factor in previous step
    bool prev_step_rejected = false;

    if (verbose) {
        std::cout << std::fixed;
        std::cout << std::setprecision(3);
    }



    // put initial conditions into output
    for(int i = 0; i < m_num_eq; i++) {
        m_output_row[i+1] = init_conds[i];
    }
    m_output.push(m_output_row);

    // work[0] is not populated on its own
    this->function_eval(m_t, m_y, m_work[0]);

    // initialize step size
    m_h = initial_h;
    if (m_verbose) {
        std::cout << "starting integration with initial state: " << vec2Str<double>(m_y) << std::endl;
        std::cout << "initial time: " << this->m_t << std::endl;
        std::cout << "current state vector: " << std::endl;
        print_2d(m_work);
        std::cout << "-----------------------------------" << std::endl;
    }

    // flags
    bool stop = false;

    while (m_t < this->m_tf) {
        bool force_this_step = false;
        this->m_step_valid = true;
        if (this->m_num_steps > max_steps) {
            // throw some error
            throw std::range_error("Too many steps taken. Calculation Terminated.");
            break;
        }
        // todo: add minimum step size?
        if (m_h == NAN || m_h == 0) {
            // throw out of range
            throw std::out_of_range("Step size Vanished. Calculation Terminated.");
        }
        // if this step would put us over the end time, reduce step size to hit right on it
        // this will cause some problems if m_h
        if (m_h + m_t > t_final) {
            m_h = t_final - m_t;
        }

        this->m_num_steps++;
        dopri5_step(m_h);

        if (m_verbose) {
            std::cout << "TIME: " << m_t << std:: endl;
            std::cout << "current -> proposed state: " << vec2Str<double>(m_y) << " -> " << vec2Str<double>(m_y1)<< std::endl;
            std::cout << "current step size: " << m_h << std::endl;
        }

        double err = this->calculate_error();
        double new_h = this->calculate_new_h(scaling_factor_old, err);
        this->m_step_valid = (err <= 1);

        if (m_verbose) {
            std::cout << "calculated error: " << err << std::endl;
            std::string stepmsg = (this->m_step_valid)?"True":"False";
            std::cout << "step valid: " << stepmsg << std::endl;
        }

        // log if valid

        if (this->m_step_valid || force_this_step) {
    
            this->m_num_accepts++;
            this->m_history.save(m_t, m_h, m_y, m_y1, m_work[0], m_work[1], this->m_dense);
            m_t += m_h;
            this->populate_output_row(m_y1);
            scaling_factor_old = fmax(err, 1e-4); // minimum error is 0.0001 for 5th order method
            // set up work for next step
            // this could be a pointer swap?
            m_work[0] = std::vector<double> (m_work[1]);
            m_y = std::vector<double> (m_y1);
            if (prev_step_rejected) {
                new_h = fmin(new_h, m_h);
                prev_step_rejected = false;
            }
            m_h = new_h;
            
        } else {

            // step is rejected
            double fac11 = pow(err, this->m_step_constant);
            new_h = m_h / fmin(1 / this->m_step_factor_min, fac11 / this->m_step_factor_safe);
            prev_step_rejected = true;
            if (this->m_num_accepts >= 1) {
                this->m_num_rejects++;
            }
            m_h = new_h;
        }
        if(verbose) {
            std::cout << "---------------------------------------------------------" << std::endl;
        }
    }

    // we are at t_final. copy the output to a vector and return
    m_output_row = std::vector<double> (m_num_eq + 1);
    std::vector<std::vector<double>> output(m_output.size(), m_output_row);
    int i = 0;
    while(!m_output.empty())
    {
        output[i] = m_output.front();
        m_output.pop();
        i++;
    }   

    return output;
}

/** adjust_h
 * 
 *  calculates the error of the previous step and adjusts (either doubles
 *  or halves) the value of h for the next step
 * 
 *  params:
 *     none (uses only state variables)
*/
template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
void DDEint_dopri_5<yfunc>::dopri_5_adjust_h() {
    // total_error is mean-squared
    double total_error = 0.0;
    for (size_t i = 0; i < this->m_num_eq; i++) {
        // algorithm for scaling factor gotten from douglas harder's lecture
        // "Runge Kutta Methods and the Dormand Prince Method"
        //total_error += (m_h * m_absolute_tolerance) / (2 * (m_tf - m_t0) * abs(m_work[3][i]));

        //total_error += (this->m_h * this->m_absolute_tolerance) / (2 * abs(this->m_work[3][i]));


        // trying out different error estimation technique (taken from dde::dopri_5.c:dopri5_error)
        double sk = this->m_absolute_tolerance + (this->m_relative_tolerance * fmax(fabs(this->m_y[i]), fabs(this->m_y1[i])));
        total_error += pow(this->m_work[3][i] / sk, 2);
    }
    //double s = pow(total_error / double(this->m_num_eq), (1.0/5.0));
    double err = sqrt(total_error / this->m_num_eq); 
    if(this->m_verbose) {
        std::cout << "error vector: " << vec2Str(this->m_work[3]) << std::endl;
        std::cout << "current s value: " << err << std::endl;
    }

    if (err >= 2) {
        this->m_h *= 2;
    } else if (err < 0.5) {
        this->m_h /=2;
        this->m_step_valid = false;
    }
}

/**
 * initializes the internal switches used to control integration.
*/
template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
void DDEint_dopri_5<yfunc>::dopri_5_initialize(
    double t_initial,
    double t_final,
    std::vector<double>& init_conds,
    double initial_h,
    double min_h,
    int max_steps,
    bool verbose,
    double absolute_tolerance,
    double relative_tolerance
) {
    // times
    this->m_t0 = t_initial;
    this->m_t = t_initial;
    this->m_tf = t_final;

    // error
    this->m_absolute_tolerance = absolute_tolerance;
    this->m_relative_tolerance = relative_tolerance;

    this->m_num_steps = 0;
    this->m_num_accepts = 0;
    this->m_step_size_min = min_h;

    // state variables
    this->m_y = std::vector<double>(init_conds);
    this->m_y1 = std::vector<double>(this->m_num_eq);

    // work array setup
    std::vector<double> work_row (this->m_num_eq, 0);
    this->m_work = std::vector<std::vector<double>> (7, work_row);
    // alias for error vector
    this->m_error_vector_ptr = &this->m_work[3];

    // Construct history
    this->m_history = History(this->m_num_eq, t_initial, initial_h, this->m_max_delays, init_conds, this->m_prehistory);
    // will repeatedly write to history
    this->m_dense = std::vector<double>(this->m_num_eq);

    // making a new row for each output line is unneccesary; std::queue.push creates a copy
    this->m_output_row = std::vector<double>(this->m_num_eq + 1);
    assert(init_conds.size() == this->m_num_eq);

    this->m_output_row[0] = this->m_t;
    assert(this->m_num_eq == init_conds.size());

    this->m_verbose = verbose;
}

#endif