#ifndef DDEINT_HPP_
#define DDEINT_HPP_

#include <vector>
#include <functional>
#include <cassert>
#include <math.h>
#include <queue>
#include "../utils/vectorops.hpp"
#include "../utils/exceptions.hpp"
#include "../history/history.hpp"

template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
class DDEint {
    protected:
        // internal constants, set during initialization
        size_t m_num_eq{ 0 }; // number of equations in function. change to int?

        // internal state variables
        std::vector<double> m_y{ NULL }; // state vector current
        std::vector<double> m_y1{ NULL }; // state vector next

        // internal storage
        std::vector<double> m_output_row;
        std::queue<std::vector<double>> m_output;
        std::vector<std::vector<double>> m_work;  // work array, stores sub-functions for rk4 method
        std::vector<double> *m_error_vector_ptr;
        
        // internal state history 
        History<double, double> m_history;
        std::vector<double> m_max_delays;
        std::vector<std::function<double(double)>> m_prehistory;
        std::vector<double> m_dense; // used for interpolating history

        // set once per call to run_rk4 or run_dopri5
        // only accessed in run - could be not state variables
        double m_t0; // initial time
        double m_t; // current time
        double m_tf; // final time
        double m_h; // current step size
        int m_num_eval{ 0 }; // number of evaluations made
        int m_num_steps;
        int m_num_accepts{0};
        int m_num_rejects{0};

        // control parameters
        double m_absolute_tolerance{1e-4}; // absolute tolerance allowed for given step
        double m_relative_tolerance{1e-4}; // relative tolerance allowed for given step
        double m_step_size_min;
        double m_step_size_max;
        double m_step_size_initial;
        bool m_step_valid{ true };
        bool m_verbose;

        // control variables used for varying the step size.

        // minimum and maxiumum bounds for how much to adjust h by each step.
        // default values pulled from dde::dopri.c:67-83
        double m_step_factor_min{0.2};
        double m_step_factor_max{10.0};
        double m_step_beta{0.04};
        double m_step_factor_safe{0.9};
        double m_step_constant{ 0.2 - m_step_beta * 0.75};



        // methods
        void rk4_single_step(double h);
        void rk4_adjust_k(std::vector<double> &source_k, std::vector<double> &state, double scalar, std::vector<double> &dest_t);
        void function_eval(double t, std::vector<double> &source, std::vector<double> &dest);
        void populate_output_row(std::vector<double> &values);

        double calculate_error();
        double calculate_new_h(double scaling_factor_old, double err);


    public:
        // constructor
        DDEint(size_t num_eq, 
                const std::vector<double>& max_delays,
                const std::vector<std::function<double(double)>>& prehistory
                );
        
        std::vector<std::vector<double>> run(
            double t_initial,
            double t_final,
            std::vector<double>& init_cond,
            double initial_h,
            double min_h, 
            int max_steps,
            double absolute_tolerance,
            double relative_tolerance,
            bool verbose=false
        );

        // returns the populated history matrix
        std::vector<std::vector<double>> run_rk4(double t_initial, double t_final, double h, std::vector<double> init_cond);
        
};

#include "ddeint.ipp"

#endif