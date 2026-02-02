/**
 * 
 *  History storage class - stores the state and derivative history of all state variables up
 *  to a maxdelay.
 * 
 * 
*/

#ifndef HISTORY_H
#define HISTORY_H

#include "../ringbuffer/compound_rb.hpp"
#include "../utils/vectorops.hpp"
#include <tuple>
#include <vector>
#include <functional>
#include <array>
#include <iostream>

template<class V, class T = double> 
class History
{
    private:
        
        T _t0;
        size_t _n;
        std::vector<std::function<V(T)>> _prehistory; // 1:1 with lag variables
        
    public:

        CompoundRingBuffer<std::array<V, 5>, T> _history;

        // default null constructor
        History() {}

        History(size_t n, 
                T t0, 
                T h0,
                const std::vector<V>& max_delays, 
                const std::vector<V>& init_conds,
                // currently prehistory functions only work as functions of T
                // assumption: prehistory functions are not linked to each other
                const std::vector<std::function<V(T)>>& prehistory) 
        { //  history.hpp:35:9: error: no matching function for call to ‘CompoundRingBuffer<std::array<double, 5>, double>::CompoundRingBuffer()’
            std::cout << "initializing history..." << std::endl;
            _t0 = t0;
            _n = n;
            std::cout << "setting up prehistory..." << std::endl;
            _prehistory = std::vector<std::function<V(T)>>(prehistory);
            // Since the user wants to pass a vector of init conds, we have to 
            // translate that into arrays since that's the ringbuffer actually
            // needs to store.
            std::vector<std::array<V, 5>> init_cond_array; 
            std::array<V, 5> init_cond_row;
            for (int i = 0; i < _n; i++) { 
                // should this pretend to be a valid entry?
                init_cond_row[0] = init_conds[0];
                init_cond_array.push_back(init_cond_row);
            }
            _history = CompoundRingBuffer<std::array<V,5>, T>(n, t0, h0, max_delays, init_cond_array);
            std::cout << "ringbuffer good" << std::endl;
        }

        // should this go into dopri_5?
        void save(T time,
                  T h,  
                  const std::vector<V>& y, 
                  const std::vector<V>& y1, 
                  const std::vector<V>& k1,
                  const std::vector<V>& k2,
                  const std::vector<V>& dense) {
            // taken from dde: dopri_5_save_history, dopri_5.c:120
            std::vector<std::array<V, 5>> toadd(_n);
            for(int i = 0; i < _n; i++)
            {
                V ydiff = y1[i] - y[i];
                V bspl = (h * k1[i])  - ydiff; // derivative (b spline)
                V inv_bspl = (-h * k2[i] + ydiff - bspl); // effect of second derivative
                std::array<V, 5> entry = {y[i], ydiff, bspl, inv_bspl, dense[i]}; // we don't have to save ydiff; can be inferred
                toadd[i] = std::move(entry); // ask professor stratton: should this be a std::move
            }
            //std::cout << "Adding to History at time " << time << ": " << arrayVector2Str<V, 5>(toadd) << std::endl;
            _history.update(time, h, toadd);
        }

        // returns the value for the given state variable at time. if time < t0, we
        // evaluate the statevar's prehistory function and return the result instead.
        V at_time(T time, size_t statevar) {
            if (time < _t0) {
                return resolve_prehistory(time, statevar);
            }
            // returns the value for the given statevar at time t
            size_t idx = _history.bisect(time);
            
            if (_history._timestamp[idx] == time) { // will err because _timestamp is private
                return _history[statevar][idx][0];
            }
            return interpolate(time, idx, statevar);
        }

        // called by at_time when time < t0
        V resolve_prehistory(T time, size_t statevar)
        {
            return _prehistory[statevar](time);
        }

        V interpolate(T target, size_t idx, size_t statevar)
        {
            // rip from dde; use hermite interpolation to predict the value between
            // idx (t too small) and idx + 1 (t too big)

            // hermite method setup-------------------------------------
            
            T t_old = _history._timestamp[idx]; // largest value of t smaller than our target
            T h = _history._h[idx];
            T theta = (target - t_old) / h;
            T theta1 = 1.0 - theta; // possible problems in integer world?
            
            V interp_value = _history[statevar][idx][0] + theta *
                (_history[statevar][idx][1] + theta1 *
                 (_history[statevar][idx][2] + theta *
                  (_history[statevar][idx][3] + theta1 *
                    (_history[statevar][idx][4]))));

            return interp_value;
            

            //  hermite method end----------------------------------------
         
            // EULER METHOD BACKUP FOR INTERPOLATION --------------------------------


            // look at dopri_5.c:120
            // either way, just have simple value-derivative pairs for now

            // hermite interpolation has a mystery extra variable so just doing euler method for now

        //     V ydiff = _history[statevar][idx-1][0] - _history[statevar][idx][0];
        //     T tdiff = _history._timestamp[idx-1] - history._timestamp[idx]; // aka h at t0
        //     V h = (target - _history._timestamp[idx-1]) / tdiff;
        //     return _history[statevar][idx][0] + (ydiff * h);
        }

};

#endif