#ifndef DOPRI_5_STEP_I
#define DOPRI_5_STEP_I

#include <cmath>

/* dopri-5 butcher tableau ----------------------------------------------------------------
0.2 | 0.2                                                                                 |
0.3 | 3/40        9/40                                                                    |
0.8 | 44/45       -56/15        32/9                                                      |
8/9 | 19372/6561  -25360/2187   64448/6561    -212/729                                    |
1   |	9017/3168 	−355/33 	    46732/5247 	  49/176 	  −5103/18656                       |
1   | 35/384 	    0 	          500/1113  	  125/192 	−2187/6784 	    11/84             |
-------------------------------------------------------------------------------	          |
    | 35/384 	    0 	          500/1113 	    125/192 	−2187/6784 	    11/84 	  0       |
    | 5179/57600 	0 	          7571/16695 	   393/640 	−92097/339200 	187/2100 	1/40    |
-------------------------------------------------------------------------------------------
*/                                                                              

// dopri5 constants
#define C2 0.2
#define C3 0.3
#define C4 0.8
#define C5 8.0 / 9.0
#define A21 0.2
#define A31 3.0 / 40.0
#define A32 9.0 / 40.0
#define A41 44.0 / 45.0
#define A42 -56.0 / 15.0
#define A43 32.0 / 9.0
#define A51 19372.0 / 6561.0
#define A52 -25360.0 / 2187.0
#define A53 64448.0 / 6561.0
#define A54 -212.0 / 729.0
#define A61 9017.0 / 3168.0
#define A62 -355.0 / 33.0
#define A63 46732.0 / 5247.0
#define A64 49.0 / 176.0
#define A65 -5103.0 / 18656.0
#define A71 35.0 / 384.0
#define A73 500.0 / 1113.0
#define A74 125.0 / 192.0
#define A75 -2187.0 / 6784.0
#define A76 11.0 / 84.0
#define E1 71.0 / 57600.0
#define E3 -71.0 / 16695.0
#define E4 71.0 / 1920.0
#define E5 -17253.0 / 339200.0
#define E6 22.0 / 525.0
#define E7 -1.0 / 40.0
// ---- DENSE OUTPUT OF SHAMPINE (1986)
#define D1 -12715105075.0 / 11282082432.0
#define D3 87487479700.0 / 32700410799.0
#define D4 -10690763975.0 / 1880347072.0
#define D5 701980252875.0 / 199316789632.0
#define D6 -1453857185.0 / 822651844.0
#define D7 69997945.0 / 29380423.0

template<void (*yfunc)(size_t, double, std::vector<double>&, std::vector<double>&, History<double,double>&)>
void DDEint_dopri_5<yfunc>::dopri5_step(double h) {

  // step 0: set up aliases for work array rows
  std::vector<double> &k1 = this->m_work[0];
  std::vector<double> &k2 = this->m_work[1];
  std::vector<double> &k3 = this->m_work[2];
  std::vector<double> &k4 = this->m_work[3];
  std::vector<double> &k5 = this->m_work[4];
  std::vector<double> &k6 = this->m_work[5];
  std::vector<double> &k7 = this->m_work[6];
  // holds |y1 - z1|
  std::vector<double> &error_estimation = this->m_work[3];
  size_t &m_num_eq = this->m_num_eq;
  double &m_t = this->m_t;
  std::vector<double> &m_y1 = this->m_y1;
  std::vector<double> &m_y = this->m_y;
  // k1 is kfinal from previous step

  // evaluate k2 at t+h*0.2
  for (size_t i = 0; i < m_num_eq; ++i) { // 22
    m_y1[i] = m_y[i] + h * A21 * k1[i];
  }
  this->function_eval(m_t + C2 * h, m_y1, k2);

  // evaluate k3 at t+h*0.3 
  for (size_t i = 0; i < m_num_eq; ++i) { // 23
    m_y1[i] = m_y[i] + h * (A31 * k1[i] + A32 * k2[i]);
  }
  this->function_eval(m_t + C3 * h, m_y1, k3);

  // evaluate k4 at t+h*0.8
  for (size_t i = 0; i < m_num_eq; ++i) { // 24
    m_y1[i] = m_y[i] + h * (A41 * k1[i] + A42 * k2[i] + A43 * k3[i]);
  }
  this->function_eval(m_t + C4 * h, m_y1, k4);

  // evaluate k5 at t+h*0.888
  for (size_t i = 0; i < m_num_eq; ++i) { // 25
    m_y1[i] = m_y[i] + h * (A51 * k1[i] + A52 * k2[i] + A53 * k3[i] + A54 * k4[i]);
  }
  this->function_eval(m_t + C5 * h, m_y1, k5);

  // evaluate k6 at t+h
  for (size_t i = 0; i < m_num_eq; ++i) { // 26
    k7[i] = m_y[i] + h * (A61 * k1[i] + A62 * k2[i] + A63 * k3[i] +
                          A64 * k4[i] + A65 * k5[i]);
  }
  double t_next = m_t + h;
  this->function_eval(t_next, k7, k6);

  // Finally, calculate k7 at t+h. The coefficients for dopri_4 are
  // the same as the estimation of y1, so y1 now holds our estimation.
  for (size_t i = 0; i < m_num_eq; ++i) { // 27
    m_y1[i] = m_y[i] + h * (A71 * k1[i] + A73 * k3[i] + A74 * k4[i] +
                        A75 * k5[i] + A76 * k6[i]);
  }
  // k2 holds our y1 for next time. This evaluation is also used to estimate
  // error in the next section. 
  this->function_eval(t_next, m_y1, k2);

  // populate history matrix with dense output, used for interpolation
  for (size_t i = 0 ; i < m_num_eq; ++i ) {
    this->m_dense[i] =
      h * (D1 * k1[i] + D3 * k3[i] + D4 * k4[i] +
           D5 * k5[i] + D6 * k6[i] + D7 * k2[i]);
  }

  // Error evaluation is k7-k6; If you sort out the coefficients,
  // you get E1-E7
  for (size_t i = 0; i < m_num_eq; ++i) {
    error_estimation[i] = h * (E1 * k1[i] + E3 * k3[i] + E4 * k4[i] +
                 E5 * k5[i] + E6 * k6[i] + E7 * k2[i]);
  }
};

#endif