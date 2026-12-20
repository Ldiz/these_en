/// \file   lattice.hpp
/// \author Léonard de Izarra <leonardizarra@gmail.com>
/// \date   Tue Jun 22 18:47:01 2010

#ifndef _LATTICE_H_
#define _LATTICE_H_

#include "globals.hpp"
#include "node.hpp"
#include "vspace.hpp"

/// \class Lattice 
/// Structurally, it's an array of nodes.
/// \param T_D the dimension of the simulation.
/// \param T_N Total number of beams.
template<size_t T_D, size_t T_N> 
class Lattice {
public:
  /// Ctor.
  Lattice () : m_cbuf (0), m_obuf (1) { }

  /// Dtor.
  ~Lattice () {
    for (size_t iX = 0; iX != m_size[0]; ++iX) {
      for (size_t iY = 0; iY != m_size[1]; ++iY) {
        for (size_t iZ = 0; iZ != m_size[2]; ++iZ) { 
          delete m_buffer[0][iX][iY][iZ]; 
          delete m_buffer[1][iX][iY][iZ];
        } //~ for iZ
      } //~ for iY
    } //~ for iX
  } //~ ~Lattice()

  /// Dimensionality of the simulation.
  size_t dimension () { 
    return T_D; 
  }

  /// Total number of beams.
  size_t nbeams () { 
    return T_N; 
  }

  /// Size accessor.
  /// \pre 0 < \a axis < T_D
  size_t size (size_t axis) {
    return m_size[axis];
  }

  /// Total number of nodes in the simulation.
  size_t population () {
    return m_buffer[m_cbuf].num_elements();
  }

  /// Node type accessor.
  node_type type  (size_t iX, size_t iY, size_t iZ) {
    return  m_buffer[m_cbuf][iX][iY][iZ]->type();
  } //~ type ()

  /// Load the velocity space discretisation created with the "vsforge" tool.
  void load_velocity_space (const char* inputFile) { 
    for (size_t iX = 0; iX != m_size[0]; ++iX) {
      for (size_t iY = 0; iY != m_size[1]; ++iY) {
        for (size_t iZ = 0; iZ != m_size[2]; ++iZ) { 
          m_buffer[m_cbuf][iX][iY][iZ]->vspace.load(inputFile);
          m_buffer[m_obuf][iX][iY][iZ]->vspace.load(inputFile); 
        } //~ for iZ
      } //~ for iY
    } //~ for iX
  } //~ load_velocity_space()

  /// Load the geometry created with the the Geom class, cf. geometry.hpp.
  void load_geometry (const char* inputFile) { 
    std::stringstream fileName; fileName << inputFile;
    std::fstream in; in.open(fileName.str().c_str(), std::fstream::in);

    // Read sizes of the simulation.
    in >> m_size[0]  >> m_size[1]  >> m_size[2];

    m_buffer[0].resize(boost::extents[m_size[0]][m_size[1]][m_size[2]]);
    m_buffer[1].resize(boost::extents[m_size[0]][m_size[1]][m_size[2]]);

    /// Nodes differentiation -- cf. node_type in globals.hpp.
    for (size_t iX = 0; iX != m_size[0]; ++iX) {
      for (size_t iY = 0; iY != m_size[1]; ++iY) {
        for (size_t iZ = 0; iZ != m_size[2]; ++iZ) {
          size_t value; in >> value;
          switch (value) {
          case Solid : {
            m_buffer[m_cbuf][iX][iY][iZ] = new Solid_Node<T_D,T_N>;
            m_buffer[m_obuf][iX][iY][iZ] = new Solid_Node<T_D,T_N>;
            break;
          } //~ case Solid
          case Fluid : {
            m_buffer[m_cbuf][iX][iY][iZ] = new Fluid_Node<T_D,T_N>;
            m_buffer[m_obuf][iX][iY][iZ] = new Fluid_Node<T_D,T_N>;  
            break;
          } //~ case Fluid
          case Bound : {
            m_buffer[m_cbuf][iX][iY][iZ] = new Bound_Node<T_D,T_N>;
            m_buffer[m_obuf][iX][iY][iZ] = new Bound_Node<T_D,T_N>;
            /// If the node is a boundary node, then we read 
            /// his normal vector from the file.
            for (size_t axis = 0; axis < T_D; ++axis) {
              double normal; in >> normal;
              m_buffer[0][iX][iY][iZ]->set_normal(axis, normal);
              m_buffer[1][iX][iY][iZ]->set_normal(axis, normal);
            }
            break;
          } //~ case Bound  
          default : {
            std::cout << "Erreur: Node type " << value << " don't exist\n";
            exit(8);
          } //~ default
          } //~ switch
        } //~ for iZ
      } //~ for iY
    } //~ for iX

    in.close();

  } //~ load_geometry ()

  /// Sets f to equilibrium on each nodes of the two buffers.
  void set_f2feq (size_t iX, size_t iY, size_t iZ) { 
    for (size_t index = 0; index < T_N; ++index) {
      double a_feq = compute_eq(iX, iY, iZ, index);
      m_buffer[m_cbuf][iX][iY][iZ]->set_f(index, a_feq); 
      m_buffer[m_obuf][iX][iY][iZ]->set_f(index, a_feq);
    } //~ for index
  } //~ set_f2feq (x,y,z)

  void set_fInPrX (size_t iX, size_t iY, size_t iZ) { 
    for (size_t index = 0; index < T_N; ++index) {
      double a_feq = compute_eq(iX, iY, iZ, index);
      double a_fneq1 = 4.*(f(iX+1, iY, iZ, index) - compute_eq(iX+1, iY, iZ, index)) -
        3.*(f(iX+2, iY, iZ, index) - compute_eq(iX+2, iY, iZ, index)) ;
      m_buffer[m_cbuf][iX][iY][iZ]->set_f(index, a_feq + a_fneq1); 
      m_buffer[m_obuf][iX][iY][iZ]->set_f(index, a_feq + a_fneq1);
    } //~ for index
  } //~ set_fInPrX (x,y,z)

  void set_fOutPrX (size_t iX, size_t iY, size_t iZ) {  
    for (size_t index = 0; index < T_N; ++index) {
      double a_feq = compute_eq(iX, iY, iZ, index); 
      double a_fneq1 = 4.*(f(iX-1, iY, iZ, index) - compute_eq(iX-1, iY, iZ, index)) - 
        3.*(f(iX-2, iY, iZ, index) - compute_eq(iX-2, iY, iZ, index));
      m_buffer[m_cbuf][iX][iY][iZ]->set_f(index, a_feq + a_fneq1); 
      m_buffer[m_obuf][iX][iY][iZ]->set_f(index, a_feq + a_fneq1);
    } //~ for index
  } //~ set_fOutPrX (x,y,z)

  /// Distribution function accessor. 
  double f (size_t iX, size_t iY, size_t iZ, size_t index) {
    return m_buffer[m_cbuf][iX][iY][iZ]->f(index);
  } //~ f ()

  /// Distribution function setter. 
  void set_f (size_t iX, size_t iY, size_t iZ, size_t index, double value) {
    m_buffer[m_cbuf][iX][iY][iZ]->set_f(index, value);
  } //~ set_f ()

  /// Reference density accessor.
  double rho0 (size_t iX, size_t iY, size_t iZ) {
    return m_buffer[m_cbuf][iX][iY][iZ]->rho0();
  } //~ rho0 ()
  
  /// Reference density setter.
  void set_rho0 (size_t iX, size_t iY, size_t iZ, double value) { 
    m_buffer[m_cbuf][iX][iY][iZ]->set_rho0(value);
    m_buffer[m_obuf][iX][iY][iZ]->set_rho0(value);
  } //~  set_rho0 ()
  
  /// Density accessor.  
  double rho (size_t iX, size_t iY, size_t iZ) {
    return m_buffer[m_cbuf][iX][iY][iZ]->rho();
  } //~ rho ()

  /// Density setter.
  void set_rho (size_t iX, size_t iY, size_t iZ, double value) { 
    m_buffer[m_cbuf][iX][iY][iZ]->set_rho(value);
    m_buffer[m_obuf][iX][iY][iZ]->set_rho(value);
  } //~ set_rho ()

  /// Macroscopic velocity accessor.  
  double u (size_t iX, size_t iY, size_t iZ, size_t axis) {
    return m_buffer[m_cbuf][iX][iY][iZ]->u(axis);
  } //~ u ()

  /// Macroscopic velocity setter.
  void set_u (size_t iX, size_t iY, size_t iZ, size_t axis, double value) { 
    m_buffer[m_cbuf][iX][iY][iZ]->set_u(axis, value);
    m_buffer[m_obuf][iX][iY][iZ]->set_u(axis, value);
  } //~ set_u ()
  
  /// Temperature accessor.  
  double theta (size_t iX, size_t iY, size_t iZ) {
    return m_buffer[m_cbuf][iX][iY][iZ]->theta();
  } //~ theta ()

  /// Temperature setter.
  void set_theta (size_t iX, size_t iY, size_t iZ, double value) {
    m_buffer[m_cbuf][iX][iY][iZ]->set_theta(value);
    m_buffer[m_obuf][iX][iY][iZ]->set_theta(value);
  } //~ theta ()

  /// Reference temperature accessor.
  double theta0 (size_t iX, size_t iY, size_t iZ) {
    return m_buffer[m_cbuf][iX][iY][iZ]->theta0();
  } //~ theta0 ()

  /// External force accessor.
  double Fext (size_t iX, size_t iY, size_t iZ, size_t axis) {
    return m_buffer[m_cbuf][iX][iY][iZ]->Fext(axis);
  } //~ Fext ()

  /// External force setter.
  void set_Fext (size_t iX, size_t iY, size_t iZ, size_t axis, double value) {
    m_buffer[m_cbuf][iX][iY][iZ]->set_Fext(axis, value);
    m_buffer[m_obuf][iX][iY][iZ]->set_Fext(axis, value);
  } //~ set_Fext ()

  /// Collision frequency accessor.
  double omega (size_t iX, size_t iY, size_t iZ) {
    return m_buffer[m_cbuf][iX][iY][iZ]->omega();
  } //~ omega ()

  /// Collision frequency setter.
  void set_omega0 (size_t iX, size_t iY, size_t iZ, double value) {
    m_buffer[m_cbuf][iX][iY][iZ]->set_omega0(value);
    m_buffer[m_obuf][iX][iY][iZ]->set_omega0(value);
  } //~ set_omega ()

  /// Compute macroscopic fields from distribution function 
  /// on every nodes of the current buffer.
  void compute_macros (size_t iX, size_t iY, size_t iZ) {
    m_buffer[m_cbuf][iX][iY][iZ]->compute_macros();
  } //~ compute_macros ()

  /// Compute equilibrium distribution function from macroscopic fields (Momenta).
  double compute_eq (size_t iX, size_t iY, size_t iZ, size_t index) { 
    return m_buffer[m_cbuf][iX][iY][iZ]->compute_eq(index);
  } //~ compute_eq ()

  /// Compute macroscopic fields on every nodes of the current buffer.
  void compute_macros () {
    for (size_t iX=0; iX < m_size[0]; ++iX) {
      for (size_t iY=0; iY < m_size[1]; ++iY) {
        for (size_t iZ=0; iZ < m_size[2]; ++iZ) {   
          m_buffer[m_cbuf][iX][iY][iZ]->compute_macros(); 
        } //~ for iZ
      } //~ for iY
    } //~ for iX 
  } //~  compute_macros ()

  /// Simulation step procedure.
  void propagate_and_collide () {
    propagate();
    compute_macros();
    collide(); 
  } //~ propagate_and_collide ()

  /// Collisions.
  void collide () {
    for (size_t iX=0; iX < m_size[0]; ++iX) {
      for (size_t iY=0; iY < m_size[1]; ++iY) {
        for (size_t iZ=0; iZ < m_size[2]; ++iZ) {   
          m_buffer[m_cbuf][iX][iY][iZ]->collide();
        } //~ for iZ
      } //~ for iY
    } //~ for iX 
  } //~ collide ()

  /// Buffer swapping -- double buffering.
  void swap () {
    m_cbuf += 1; m_cbuf %= 2;
    m_obuf += 1; m_obuf %= 2;
  } //~ swap()

  /// Flux limiter's Psi function.
  double psi(double r) {
    // Minmod 
    //return std::max(0.,std::min(1.,r));
    // Superbee
    //return std::max(0.,std::max(std::min(2.*r,1.),std::min(r,2.)));
    // Koren
    return std::max(0.,std::min(std::min(2.*r,(2.+r)/3.),2.));
    // MC
    //return std::max(0.,std::min(std::min(2.*r,.5*(1.+r)),2.));
  } //~ psi()

  /// Propagation.  
  void propagate () {

    /// Transport along X.
    for (size_t iX = 0; iX < m_size[0]; ++iX) {
      for (size_t iY = 0; iY < m_size[1]; ++iY) {
        for (size_t iZ = 0; iZ < m_size[2]; ++iZ) {     

          node_type currentNode = m_buffer[m_cbuf][iX][iY][iZ]->type();

          if (currentNode != Solid) {
            
            for (size_t index = 0; index < T_N; ++index) {
            
              int vu = m_buffer[m_cbuf][iX][iY][iZ]->vspace.vunit(index,0);

              size_t next  = (iX + vu + 2*m_size[0])%m_size[0];
              node_type nextNode = m_buffer[m_cbuf][next][iY][iZ]->type();

              size_t pre   = (iX - vu + 2*m_size[0])%m_size[0];   
              node_type preNode = m_buffer[m_cbuf][pre][iY][iZ]->type();
              
              size_t pre2  = (iX - 2*vu + 2*m_size[0])%m_size[0];
              node_type pre2Node = m_buffer[m_cbuf][pre2][iY][iZ]->type();

              double fnext = m_buffer[m_cbuf][next][iY][iZ]->f(index); 
              double f = m_buffer[m_cbuf][iX][iY][iZ]->f(index);  
              double fpre = m_buffer[m_cbuf][pre][iY][iZ]->f(index); 
              double fpre2 = m_buffer[m_cbuf][pre2][iY][iZ]->f(index);
                          
              if (preNode == Solid || (preNode == Bound && (iX == 0 || iX == (m_size[0]-1)))) {
                fpre = (4./3.)*f - (1./3.)*fnext;
                fpre2 = (4./3.)*fpre - (1./3.)*f;
              }
              else if (pre2Node == Solid || pre2Node == Bound) 
                fpre2 = (4./3.)*fpre - (1./3.)*f;
             
              double a  = f - fpre;
              double b  = fnext - f;
              double rb = (fpre - fpre2)/(f - fpre);
            
              double absv  = m_buffer[m_cbuf][iX][iY][iZ]->vspace.vabs(index,0);  
              double absv2 = absv*(1.-absv)/2.;

              m_buffer[m_obuf][iX][iY][iZ]->
                set_f(index,f - absv*a - absv2*(psi(a/b)*b - psi(rb)*a));
                        
            } //~ for index

          } //~ if != Solid
        } //~ for iZ
      } //~ for iY
    } //~ for iX 
    swap();

    /// Transport along Y.  
    if (T_D >= 2) { // i.e. if we run a D>1 simulation.
      for (size_t iX=0; iX < m_size[0]; ++iX) {
        for (size_t iY=0; iY < m_size[1]; ++iY) {
          for (size_t iZ=0; iZ < m_size[2]; ++iZ) {    
    
            node_type currentNode = m_buffer[m_cbuf][iX][iY][iZ]->type();
              
            if (currentNode != Solid) {

              for (size_t index=0; index < T_N; ++index) {

                int vu = m_buffer[m_cbuf][iX][iY][iZ]->vspace.vunit(index,1);

                size_t next  = (iY +   vu + 2*m_size[1])%m_size[1];
                node_type nextNode = m_buffer[m_cbuf][iX][next][iZ]->type();
                
                size_t pre   = (iY -   vu + 2*m_size[1])%m_size[1];
                node_type preNode = m_buffer[m_cbuf][iX][pre][iZ]->type();
                
                size_t pre2  = (iY - 2*vu + 2*m_size[1])%m_size[1];
                node_type pre2Node = m_buffer[m_cbuf][iX][pre2][iZ]->type();
                
                double fnext = m_buffer[m_cbuf][iX][next][iZ]->f(index);
                double f     = m_buffer[m_cbuf][iX][iY][iZ]->f(index);
                double fpre  = m_buffer[m_cbuf][iX][pre][iZ]->f(index);
                double fpre2 = m_buffer[m_cbuf][iX][pre2][iZ]->f(index);
                       
                if (preNode == Solid || (preNode == Bound && (iY == 0 || iY == (m_size[1]-1)))) {
                  fpre = (4./3.)*f - (1./3.)*fnext;
                  fpre2 = (4./3.)*fpre - (1./3.)*f;
                }
                else if (pre2Node == Solid || pre2Node == Bound) 
                  fpre2 = (4./3.)*fpre - (1./3.)*f;

                double a  = f - fpre;
                double b  = fnext - f;
                double rb = (fpre - fpre2)/(f - fpre);
             
                double absv  = m_buffer[m_cbuf][iX][iY][iZ]->vspace.vabs(index,1);  
                double absv2 = absv*(1.-absv)/2.;

                m_buffer[m_obuf][iX][iY][iZ]->
                  set_f(index,f - absv*a - absv2*(psi(a/b)*b - psi(rb)*a));
                           
              } //~ for index
            } //~ if != Solid
          } //~ for iZ
        } //~ for iY
      } //~ for iX 
      swap();
    } //~ if (T_D >= 2)

    /// Transport in direction Z.
    // if (T_D == 3) { // i.e. if we run a 3D simulation.
    // 
    // } //~ if (T_D == 3)
   
  } //~ propagate ()

private:
  /// The main simulation container.
  // m_buffer contain 2 buffers (boost::array<-,2>).
  // Each one is a 3-dimensional array boost::multi_array<-,3> 
  // of pointers on nodes  Node<T_D, T_N>*.
  boost::array<boost::multi_array<Node<T_D, T_N>*,3>,2> m_buffer;
 
  /// Size of the simulation.
  boost::array<size_t,3> m_size;
  /// The current buffer.
  unsigned short int m_cbuf;
  /// The other buffer.
  unsigned short int m_obuf;

}; //~ class Lattice 

#endif /* _LATTICE_H_ */
