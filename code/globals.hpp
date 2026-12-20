/// \file   globals.hpp
/// \author Léonard Izarra <leonardizarra@gmail.com>
/// \date   Tue Jun 22 18:46:49 2010
/// \brief  Global definitions
 
#ifndef _GLOBALS_H_
#define _GLOBALS_H_

#include <boost/multi_array.hpp>
#include <boost/array.hpp>

#include <fstream>
#include <iostream>
#include <sstream>

#include <cmath>
#include <limits>

enum node_type {Solid = 0, Fluid = 1, Bound = 2};

#define PRECISION std::numeric_limits<double>::digits10

#endif /* _GLOBALS_H_ */

