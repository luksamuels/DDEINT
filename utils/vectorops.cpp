#include "vectorops.hpp"

// scalar multiply a vector
void scalar_mult(std::vector<double> &vec , double mult) {
    for(int i=0; i < vec.size(); i++)
    {
        vec[i] *= mult;
    }
}

template <typename T>
std::vector<T> scalar_copy(std::vector<T> &vec, double scalar)
{
    std::vector<T> returnVec(vec.size());
    for(int i = 0; i < vec.size(); i++)
    {
        returnVec[i] = vec[i] * scalar;
    }
    return returnVec;
}

// adds vec2 to vec1
void vector_add(std::vector<double> &vec1, std::vector<double> &vec2)
{
    assert(vec1.size() == vec2.size());
    for(int i = 0; i < vec1.size(); i++)
    {  
        vec1[i] += vec2[i];
    }
}

// adds 4 vectors. Useful for runge-kutta 4.
void vector_add4(std::vector<double> &v1, std::vector<double> &v2, std::vector<double> &v3, std::vector<double> &v4)
{
    assert(v1.size() == v2.size() && v1.size() == v3.size() && v1.size() == v4.size());
    for(int i = 0; i < v1.size(); i++)
    {
        v1[i] += (v2[i] + v3[i] + v4[i]);
    }
}


void print_vec(std::vector<double> &vec)
{
    std::cout << "[";
    if(vec.size() > 0){
        std::cout << vec[0];
        for(int i = 1; i < vec.size() ; i++)
        {
            std::cout << " " << vec[i];
        }
    }
    std::cout << "]";
}