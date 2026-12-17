#include <iostream>
#include <string>

#include "deck_reader.hpp"
#include "solver.hpp"

int main(int argc, char **argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: simucell2d <parameter file>" << std::endl;
        return 1;
    }

    try
    {
        const sc2d::global_simulation_parameters p = sc2d::deck::read(argv[1]);
        sc2d::solver s(p);
        s.run();
    }
    catch (const std::exception &e)
    {
        std::cerr << "error: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}
