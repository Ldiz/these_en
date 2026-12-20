/**
 * @file   poiseuille_pr.cpp
 * @author Léonard de Izarra <leonardizarra@gmail.com>
 * @date   Wed Jan 12 21:08:31 2011
 */

#include "maBLB.hpp"

using namespace std;

const size_t TD=2, TN=16;
const size_t Lx=250, Ly=25;
double Ly0, Lx0;
double rhoIn = 3, rhoOut = 1.;

void Create_geometry () {
  Geom G(Lx,Ly,1); 

  G.box();
  Ly0 = (double)Ly;
  Lx0 = (double)Lx;
  G.creat_boundary(); 
  G.save("in_geom.txt");
  G.save_with_coord("coord_geom.txt");
  G.infos();
} //~ Geometry ()

double rhoXlin (size_t iX) {
  return (rhoOut - rhoIn) * iX / Lx + rhoIn;
}

void Init (Lattice<TD,TN> & Lattice, double Kn, double Ma) {

  double c0 = std::sqrt(Lattice.theta0(0,0,0)); 
  double uMax = Ma * c0;
  double nu0 = Kn * Ly0 * c0 / sqrt(2.5);

  for (size_t iX = 0; iX != Lattice.size(0); ++iX) {
    for (size_t iY = 0; iY != Lattice.size(1); ++iY) { 
      Lattice.set_omega0(iX, iY, 0, 1./(nu0 / (c0*c0) + 1./2.));
      Lattice.set_rho(iX, iY, 0, 1.);
      Lattice.set_rho0(iX, iY, 0, 1.);
           
      for (size_t axis = 0; axis != Lattice.dimension(); ++axis) {
        Lattice.set_u(iX, iY, 0, axis, 0.);    
        Lattice.set_Fext(iX, iY, 0, axis, 0.);       
      } //~ for axis
      Lattice.set_theta(iX, iY, 0, Lattice.theta0(0,0,0));
    } //~ for iY
  } //~ for iX

  for (size_t iX = 0; iX != Lattice.size(0); ++iX) {
    for (size_t iY = 1; iY != Lattice.size(1)-1; ++iY) { 
      Lattice.set_rho(iX, iY, 0, rhoXlin(iX));
    } //~ for iY
  } //~ for iX

  for (size_t iX = 0; iX != Lattice.size(0); ++iX) {
    for (size_t iY = 0; iY != Lattice.size(1); ++iY) { 
      Lattice.set_f2feq(iX, iY, 0);
    } //~ for iY
  } //~ for iX

} //~ Init ()

void PrBounds (Lattice<TD,TN> & Lattice, double Kn, double Ma) {

  double c0 = std::sqrt(Lattice.theta0(0,0,0)); 
  double uMax = Ma * c0;
  double nu0 = Kn * Ly0 * c0 / sqrt(2.5);
 
  for (size_t iY = 1; iY != Ly-1; ++iY) { 

    /// Inlet.
    Lattice.set_rho(0, iY, 0, rhoXlin(0));
    /// Macroscopic fields extrapolation.
    Lattice.compute_macros(1,iY,0);
    Lattice.compute_macros(2,iY,0);
    Lattice.set_u(0, iY, 0, 0, 4.*Lattice.u(1, iY, 0, 0) 
                  - 3.*Lattice.u(2, iY, 0, 0)); 
    Lattice.set_u(0, iY, 0, 1, 4.*Lattice.u(1, iY, 0, 1) 
                  - 3.*Lattice.u(2, iY, 0, 1)); 
    Lattice.set_theta(0, iY, 0, 4.*Lattice.theta(1, iY, 0) 
                      - 3.*Lattice.theta(2, iY, 0)); 
    /// Non-equilibrium distribution function extrapolation.
    Lattice.set_fInPrX(0, iY, 0);

    /// Outlet.
    Lattice.set_rho(Lx-1, iY, 0, rhoXlin(Lx));
    /// Macroscopic fields extrapolation.
    Lattice.compute_macros(Lx-2,iY,0);
    Lattice.compute_macros(Lx-3,iY,0);
    Lattice.set_u(Lx-1, iY, 0, 0,4.*Lattice.u(Lx-2, iY, 0, 0)
                  - 3.*Lattice.u(Lx-3, iY, 0, 0)); 
    Lattice.set_u(Lx-1, iY, 0, 1, 4.*Lattice.u(Lx-2, iY, 0, 1)
                  - 3.*Lattice.u(Lx-3, iY, 0, 1)); 
    Lattice.set_theta(Lx-1, iY, 0, 4.*Lattice.theta(Lx-2, iY, 0)
                      - 3.*Lattice.theta(Lx-3, iY, 0)); 
    /// Non-equilibrium distribution function extrapolation.
    Lattice.set_fOutPrX(Lx-1, iY, 0);

  } //~ for iY

} //~ PrBounds ()

void Save (Lattice<TD,TN> & Lattice, double Kn, double Ma){
  double theta0 = Lattice.theta0(0,0,0); 
  double uMax = Ma * std::sqrt(theta0);
  double c0 = std::sqrt(Lattice.theta0(0,0,0)); 
  double nu0 = Kn * Ly0 * c0 / sqrt(2.5);
  std::ofstream o; 
  o.precision(PRECISION);  

  o.open("sim.res", std::ofstream::app);
  for (size_t iX = 0; iX != Lattice.size(0); ++iX) {
    for (size_t iY = 0; iY != Lattice.size(1); ++iY) { 
      Lattice.compute_macros(iX, iY, 0);
      o << std::setprecision(12) << Lattice.rho(iX, iY, 0) << " " 
        << Lattice.rho(iX, iY, 0) - rhoXlin(iX) << " "; 
      double u_sq = 0;
      for (size_t axis = 0; axis < Lattice.dimension(); ++axis) {
        o << std::setprecision(12) << Lattice.u(iX, iY, 0, axis)/uMax << " "; 
        u_sq += std::pow(Lattice.u(iX, iY, 0, axis),2);
      } //~ for axis
      o << std::setprecision(12) << std::sqrt(u_sq)/uMax << " ";
      o << std::setprecision(12) << Lattice.theta(iX, iY, 0) 
        / Lattice.theta0(0,0,0) << " ";  
      o << std::setprecision(12) <<
        Lattice.rho(iX, iY, 0) * Lattice.theta(iX, iY, 0) / Lattice.theta0(0,0,0) << "\n";
    } //~ for iY
    o <<  "\n";
  }//~ for iX
  o <<  "\n\n";
  o.close();
    
  o.open("u_vec.res", std::ofstream::app);
  for (size_t iX = 0; iX != Lattice.size(0); ++iX) {
    for (size_t iY = 0; iY != Lattice.size(1); ++iY) { 
      if ( (iX % 1 == 0) && (iY % 1 == 0)) {
        o << iX << " " << iY << " "; 
        for (size_t axis = 0; axis < Lattice.dimension(); ++axis)
          o << std::setprecision(12) << Lattice.u(iX, iY, 0, axis)/uMax << " "; 
        o << std::endl;
      } //~ if
    } //~ for iY
  }//~ for iX
  o << "\n\n";
  o.close();

  o.open("profils.res", std::ofstream::app); 
  o << "#Kn = " << Kn << "\n";
  for (size_t iY = 0; iY != Lattice.size(1); ++iY) { 
    o << Lattice.rho(Lx-1, iY, 0) << " ";  
    o << Lattice.u(Lx-1, iY, 0, 0)/uMax << " ";  
    o << Lattice.u(Lx-1, iY, 0, 1)/uMax << " "; 
    o << Lattice.theta(Lx-1, iY, 0)/theta0 << " "; 
    o << Lattice.rho(Lx-1, iY, 0)*Lattice.theta(Lx/2, iY, 0)/theta0 << " "; 
    o << std::endl;
  } //~ for iY
  o << "\n\n";
  o.close(); 

  o.open("profilsX.res", std::ofstream::app); 
  o << "#Kn = " << Kn << "\n";
  for (size_t iX = 0; iX != Lx; ++iX) { 
    o << Lattice.rho(iX, Ly/2, 0) << " ";  
    o << Lattice.rho(iX, Ly/2, 0) - rhoXlin(iX) << " ";  
    o << Lattice.u(iX, Ly/2, 0, 0)/uMax << " ";  
    o << Lattice.u(iX, Ly/2 , 0, 1)/uMax << " "; 
    o << Lattice.theta(iX, Ly/2, 0)/theta0 << " "; 
    o << Lattice.rho(iX, Ly/2, 0)*Lattice.theta(iX, Ly/2, 0)/theta0 << " ";  
    o << (Lattice.rho(iX, Ly/2, 0) - rhoXlin(iX)) / theta0 << " "; 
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
  bool conv = false; double last = 1., present, epsilon = 5e-6;
  size_t time = 0, save_step = 10;
 
  while ( !conv ) { 
    PrBounds(L,Kn,Ma);
    L.propagate_and_collide(); 

    // Convergence test.
    present = 0.;
    for (size_t iY = 0; iY != Ly; ++iY) {
      L.compute_macros(Lx/2.,iY,0);
      present += std::abs(L.u(Lx/2,iY,0,0));
    } //~ for iY

    if ( time % save_step == 0 ) {  
      //Save(L,Kn,Ma); 
      std::cout << "espilon = " << std::abs(present - last) << "\n";
    } time++;

    if ( std::abs(present - last) < epsilon ) {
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
