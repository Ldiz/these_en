/**
 * @file   poiseuille_fext.cpp
 * @author Léonard de Izarra <leonardizarra@gmail.com>
 * @date   Wed Jan 12 21:08:31 2011
 */

#include "maBLB.hpp"

using namespace std;

const size_t TD=2, TN=16;
const size_t Lx=4, Ly=15;

void Create_geometry () {
  Geom G(Lx,Ly,1); 

  for (size_t iX = 0; iX != Lx; ++iX) {
    for (size_t iY = 0; iY != Ly; ++iY) { 
      if ( iY == 0 || iY == Ly-1)  G.set_node_type(iX, iY, 0, Solid);
      else G.set_node_type(iX, iY, 0, Fluid);
    } //~ for iY
  } //~ for iX

  G.creat_boundary(); 
  G.save("in_geom.txt");
  G.save_with_coord("coord_geom.txt");
  G.infos();
} //~ Geometry ()

void Init (Lattice<TD,TN> & Lattice, double Kn, double Ma) {

  double theta0 = Lattice.theta0(0,0,0);
  double uMax = Ma * std::sqrt(theta0);
  double nu0 = Kn * ((double)Ly-2.) * std::sqrt(theta0) / std::sqrt(2.5);

  for (size_t iX = 0; iX != Lattice.size(0); ++iX) {
    for (size_t iY = 0; iY != Lattice.size(1); ++iY) { 

      Lattice.set_omega0(iX, iY, 0, 1./(nu0/theta0 + .5));  
      Lattice.set_Fext(iX, iY, 0, 0, 8. * uMax * nu0 /(((double)Ly-2.)*((double)Ly)-2.)); 
      Lattice.set_Fext(iX, iY, 0, 1, 0.);
      Lattice.set_rho(iX, iY, 0, 1.);
      Lattice.set_rho0(iX, iY, 0, 1.);
     
      for (size_t axis = 0; axis != Lattice.dimension(); ++axis) {
        Lattice.set_u(iX, iY, 0, axis, 0.);           
      } //~ for axis
        
      Lattice.set_theta(iX, iY, 0, Lattice.theta0(0,0,0)); 
        
      Lattice.set_f2feq(iX, iY, 0);
    } //~ for iY
  } //~ for iX

} //~ Init ()

void Save (Lattice<TD,TN> & Lattice, double Kn, double Ma) {
  double theta0 = Lattice.theta0(0,0,0); 
  double uMax = Ma * std::sqrt(theta0);
  std::ofstream o; 
  o.precision(PRECISION);
  o.open("profils.res", std::ofstream::app); 

  o << "#Kn = " << Kn << "\n";
  for (size_t iY = 0; iY != Lattice.size(1); ++iY) { 
    Lattice.compute_macros(Lx/2, iY, 0);
    o << Lattice.rho(Lx/2, iY, 0) << " ";  
    o << Lattice.u(Lx/2, iY, 0, 0)/uMax << " ";  
    o << Lattice.u(Lx/2, iY, 0, 1)/uMax << " "; 
    o << Lattice.theta(Lx/2, iY, 0)/theta0 << " "; 
    o << Lattice.rho(Lx/2, iY, 0)*Lattice.theta(Lx/2, iY, 0)/theta0 << " "; 
    o << std::endl;
  } //~ for iY
  o << "\n\n";

  o.close();
} //~ Save ()

int main(int argc, char *argv[]) {  
  // L : Lattice<Dimension, Total_number_of_beams> ...
  Lattice<TD,TN> L;
  
  // Creat geometry ... 
  Create_geometry();

  // Load geometry ... 
  L.load_geometry("in_geom.txt");

  // Load velocity space ...
  L.load_velocity_space("vspace.txt");

  // The Mach number (Ma = uMax/c0).
  double Ma = .01;  

  // The Knudsen number. 
  double Kn = .01;

  // Then Init ...
  Init(L,Kn,Ma);

  // Main loop over time ...
  bool conv = false; double last = 1., present, epsilon = 1e-8;      
  size_t time = 0, save_step = 100;

  while ( !conv ) { 
    L.propagate_and_collide(); 
   
    // Convergence test.
    present = 0.;
    for (size_t iY = 0; iY != Ly; ++iY) {
      L.compute_macros(L.size(0)/2.,iY,L.size(2));
      present += std::abs(L.u(L.size(0)/2.,iY,L.size(2),0));
    } //~ for iY

    if ( time % save_step == 0 ) {  
      Save(L,Kn,Ma); 
      std::cout << "espilon = " << std::abs(present - last) << "\n";
    } time++;
    
    if ( std::abs(present - last) < epsilon || std::abs(present - last) > 10) {
      Save(L,Kn,Ma);
      conv = true;
    } //~ if (conv)
    last = present;
    //~ Convergence test.
    
  } //~ while ( !conv )

  // The End.
  std::cout << "\nThe Simulation is done.\n";
  return 0;
}
