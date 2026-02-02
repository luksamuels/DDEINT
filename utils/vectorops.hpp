#ifndef _VECTOROPS_H_
#define _VECTOROPS_H_

#include <vector>
#include <assert.h>
#include <iostream>
#include <string>

// multiplies a vector by a scalar.
void scalar_mult(std::vector<double> &vec , double mult);
// adds vec2 to vec1
void vector_add(std::vector<double> &vec1, std::vector<double> &vec2);
// adds vectors 2, 3, and 4 to v1
void vector_add4(std::vector<double> &v1, std::vector<double> &v2, std::vector<double> &v3, std::vector<double> &v4);
template <typename T>
std::vector<T> scalar_copy(std::vector<T> &vec, double scalar);
// prints a vector to console.
void print_vec(std::vector<double> &vec);

// better than print
template <class T>
std::string vec2Str(std::vector<T> &vec) {
    std::string retStr("[");
    if(vec.size() > 0)
    {
        retStr.append(std::to_string(vec[0]));
        for(int i = 1; i < vec.size() ; i++)
        {
            retStr.append(" ");
            retStr.append(std::to_string(vec[i]));
        }
    }
    retStr.append("]");
    return retStr;
}

template<class T>
void print_2d(std::vector<std::vector<T>>& vec)
{
    if (vec.size() > 0) {
        
        std::cout << vec2Str<T>(vec[0]) << std::endl;

        for (int i = 1; i < vec.size(); i++) {
            std::cout << vec2Str<T>(vec[i]) << std::endl;
        }
    }
}

template<class T, int n>
std::string array2Str(std::array<T, n> &arr) {
    std::string retstring = "[";
    if (arr.size() > 0) {
        retstring.append(std::to_string(arr[0]));
    }
    for (int i = 1; i < n; i++) {
        retstring.append(" ");
        retstring.append(std::to_string(arr[i]));
    }
    retstring.append("]");
    return retstring;
}

template<class T, int n>
std::string arrayVector2Str(std::vector<std::array<T, n>> &vec) {
    std::string retstring = "{";
    if (vec.size() > 0) {
        retstring.append(array2Str<T,n>(vec[0]));
    }
    for (int i = 1; i < vec.size(); i++) {
        retstring.append(" ");
        retstring.append(array2Str<T,n>(vec[i]));
    }
    retstring.append("}");
    return retstring;
}

#endif