/**
 * @file   geoforge.cpp
 * @author Leonard de Izarra <leonardizarra@gmail.com>
 * @date   Sun Aug 21 20:10:51 2011
 * 
 */
#include "geometry.hpp"
#include <iostream>

int main(int argc, char* argv[])
{
  switch ( argc ) 
    {
    case 3: 
      {
        Geom G;
        G.load(argv[1]);
        G.creat_boundary();
        G.save(argv[2]);   
        G.infos();
        std::cout << "Done.\n";
        return 0;
      }
    case 4: 
      {
        Geom G;
        G.load(argv[1]); 
        G.creat_boundary();
        G.save(argv[2]);
        G.save_with_coord(argv[3]);
        G.infos();
        std::cout << "Done.\n";
        return 0;
      }
    default: 
      {
        std::cout << "Usage: geoforge inputFile outputFile [CoordOutputFile]\n";
        exit(1);
      }
    }
}
