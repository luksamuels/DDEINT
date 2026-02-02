#ifndef EXEPTIONS_H
#define EXEPTIONS_H

#include <stdexcept>

// code taken from https://stackoverflow.com/questions/24469927/does-c-have-an-equivalent-to-nets-notimplementedexception
class NotImplementedError : public std::logic_error {
    public:
        NotImplementedError() : 
            std::logic_error("No implemented version of current function."
                             "Use a child class where this function is defined.") { };
};

#endif