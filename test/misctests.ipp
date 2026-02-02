#ifndef MISCTESTS2_H
#define MISCTESTS2_H

#include "misctests.hpp"

template<void (*myfunc)(int)>
void Testma<myfunc>::print_id() {


    cout << this->_id << endl;
}

#endif