#ifndef _DDEINT_DOPRI_5_H_
#define _DDEINT_DOPRI_5_H_

#include "../base/ddeint.hpp"

template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
class DDEint_dopri_5 : public DDEint<yfunc> {
    protected:

        void dopri5_step(double h);
        void dopri_5_adjust_h();
        void dopri_5_initialize(double t_initial,
                                double t_final,
                                std::vector<double>& init_conds,
                                double initial_h,
                                double min_h,
                                int max_steps,
                                bool verbose,
                                double absolute_tolerance,
                                double relative_tolerance);

    public:
        DDEint_dopri_5(size_t num_eq,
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
};

#include "dopri_5_step.ipp"
#include "dopri_5.ipp"

#endif