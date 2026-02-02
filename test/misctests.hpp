#ifndef MISCTESTS_H
#define MISCTESTS_H

#include <functional>
#include <iostream>

using namespace std;

template<void (*myfunc)(int)>
class Testma {
    public:
        int _id;

        Testma(int id)
        : _id(id) {}

        void runfunc(int a) {
            myfunc(a);
        }

        void print_id();

        void runfunc2(int a);
};

template<const int a>
class Simple {
    public:
        Simple() {}

        void print_a() {
            cout << a << endl;
        }
};

#include "misctests.ipp"


template<void (*myfunc)(int)>
void Testma<myfunc>::runfunc2(int a) {
    (myfunc(a+4));
};

#endif