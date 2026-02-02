#include "misctests.hpp"
#include <iostream>
#include "../utils/exceptions.hpp"

// void printRingBuffer(int a) {
//     bool verbose = true;

//     if (verbose) {
//             cout << "got this far!";
//             RingBuffer<array<double,5>> asdf = m_history._history[0];
//             for (int i = 0; i < 5; i++) {
//                 double time = m_history._history._timestamp[i];
//                 cout << time << " " << m_history.at_time(time, 0) << endl;
//             }
//         }
// }

using namespace std;

void foo(int a) {
    cout << a << endl;
}

int main() {
    
    Testma<foo> test1(89);

    cout << "id: " << test1._id  << endl;

    test1.runfunc(0);
    test1.runfunc2(0);

    Simple<7> mySimple;
    mySimple.print_a();

    return 0;
}


