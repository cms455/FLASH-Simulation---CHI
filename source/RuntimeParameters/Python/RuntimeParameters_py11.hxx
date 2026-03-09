#ifndef RUNTIMEPARAMETERS_PYTHON_H
#define RUNTIMEPARAMETERS_PYTHON_H
#include <pybind11/pybind11.h>

#include <string>

class RP
{
public:
    RP(const char *name);
    std::string mName;
};

class rpReal: public RP
{
public:
    using RP::RP;
    double getVal();
    void setVal(double val);
private:
    double mVal;
};

class rpInt: public RP
{
public:
    using RP::RP;
    int getVal();
    void setVal(int val);
private:
    int mVal;
};

class rpLog: public RP
{
public:
    using RP::RP;
    bool getVal();
    void setVal(int val);
private:
    bool mVal;
};

class rpStr: public RP
{
public:
    using RP::RP;
    std::string getVal();
    void setVal(const char *val);
private:
    std::string mVal;
};


namespace py=pybind11;
void RuntimeParameters_py11(py::module &m);

#else
#endif
