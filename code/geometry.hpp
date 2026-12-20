/**
 * @file   geometry.hpp
 * @author Léonard de Izarra <leonardizarra@gmail.com>
 * @date   Wed Jun  2 20:57:13 2010
 * 
 */

#ifndef _GEOMETRY_H_
#define _GEOMETRY_H_

#include "globals.hpp"

/**
 * @class Geom
 * 
 */
class Geom {
public:  
  /// Default Ctor. -- Creat an empty geometry.
  Geom () { }

  /// Ctor. -- Creat geometry from picture created with the png2txt script.
  Geom (const char* inputFile) {
    std::stringstream fileName; fileName << inputFile;
    std::fstream in; in.open(fileName.str().c_str(), std::fstream::in);
    
    in >> m_lx  >> m_ly  >> m_lz;

    m_geom.resize(boost::extents[m_lx][m_ly][m_lz]);
    m_normal.resize(boost::extents[m_lx][m_ly][m_lz][3]);

    for (int k=0; k != m_lz; ++k) 
      for (int j=0; j != m_ly; ++j) 
        for (int i=0; i != m_lx; ++i) 
          {
            int value; 
            in >> value;
            m_geom[i][j][k] = static_cast<node_type>(value);
          }

    in.close();
  }

  /// Ctor. -- Creat an empty geometry of size (lx,ly,lz).  
  Geom (size_t lx, size_t ly, size_t lz) 
    : m_lx(lx), m_ly(ly), m_lz(lz)
  {
    m_geom.resize(boost::extents[m_lx][m_ly][m_lz]);  
    std::fill(m_geom.data(), m_geom.data() + m_geom.num_elements(), Fluid); 

    m_normal.resize(boost::extents[m_lx][m_ly][m_lz][3]);
    std::fill(m_normal.data(), m_normal.data() + m_normal.num_elements(), 0.);
  }

  void set_node_type (size_t iX, size_t iY, size_t iZ, node_type NodeType) {
    m_geom[iX][iY][iZ] = NodeType;
  }

  void creat_boundary () {
    m_geom_tmp.resize(boost::extents[m_lx][m_ly][m_lz]);  
    m_geom_tmp = m_geom;

    for(;;) {
      /// Make the geometry clean ...
      for (int i=0; i != m_lx; ++i) 
        for (int j=0; j != m_ly; ++j) 
          for (int k=0; k != m_lz; ++k) 
            {
              int inext  = (i + 1 + 2*m_lx)%m_lx;
              int ipre   = (i - 1 + 2*m_lx)%m_lx;
              int jnext  = (j + 1 + 2*m_ly)%m_ly;
              int jpre   = (j - 1 + 2*m_ly)%m_ly;
              int knext  = (k + 1 + 2*m_lz)%m_lz;
              int kpre   = (k - 1 + 2*m_lz)%m_lz;
              
              if (m_geom[i][j][k] == Solid && 
                  ((m_geom[ipre][j][k] == Fluid && m_geom[inext][j][k] == Fluid) || 
                   (m_geom[i][jpre][k] == Fluid && m_geom[i][jnext][k] == Fluid) ||
                   (m_geom[i][j][kpre] == Fluid && m_geom[i][j][knext] == Fluid) ))
                {
                  m_geom_tmp[i][j][k] = Fluid;    
                }
            }
      if (m_geom == m_geom_tmp) 
        break;

      m_geom = m_geom_tmp;
    }

    /// Now, creat boundaries and find normals ...
    for (int i = 0; i != m_lx; ++i) 
      for (int j = 0; j != m_ly; ++j) 
        for (int k = 0; k != m_lz; ++k) 
          {  
            int inext  = (i + 1 + 2*m_lx)%m_lx;
            int ipre   = (i - 1 + 2*m_lx)%m_lx;
                
            if (m_geom[i][j][k] == Solid && m_geom[ipre][j][k] == Fluid)
              {
                m_geom[i][j][k] = Bound;
                m_normal[i][j][k][0] = -1;
              }
            else if (m_geom[i][j][k] == Solid && m_geom[inext][j][k] == Fluid)
              {
                m_geom[i][j][k] = Bound;
                m_normal[i][j][k][0] = 1;
              }

            int jnext  = (j + 1 + 2*m_ly)%m_ly;
            int jpre   = (j - 1 + 2*m_ly)%m_ly;
            
            if ((m_geom[i][j][k] == Solid || m_geom[i][j][k] == Bound) 
                && m_geom[i][jpre][k] == Fluid)
              {
                m_geom[i][j][k] = Bound;
                m_normal[i][j][k][1] = -1;
              }
            else if ((m_geom[i][j][k] == Solid || m_geom[i][j][k] == Bound)
                     && m_geom[i][jnext][k] == Fluid)
              {
                m_geom[i][j][k] = Bound;
                m_normal[i][j][k][1] = 1;
              }

            if (m_lz != 1)
              {
                int knext  = (k + 1 + 2*m_lz)%m_lz;
                int kpre   = (k - 1 + 2*m_lz)%m_lz;
                  
                if ((m_geom[i][j][k] == Solid || m_geom[i][j][k] == Bound) 
                    && m_geom[i][j][kpre] == Fluid)
                  {
                    m_geom[i][j][k] = Bound;
                    m_normal[i][j][k][2] = -1;
                  }
                else if ((m_geom[i][j][k] == Solid || m_geom[i][j][k] == Bound)
                         && m_geom[i][j][knext] == Fluid)
                  {
                    m_geom[i][j][k] = Bound;
                    m_normal[i][j][k][2] = 1;
                  }
              }
          }
  
    /// Finally, we normalise normals ...
    for (int i = 0; i != m_lx; ++i) 
      for (int j = 0; j != m_ly; ++j) 
        for (int k = 0; k != m_lz; ++k) 
          {         
            double norm = 0.;
            if (m_lz == 1)
              {
                for (int l = 0; l != 2; ++l)
                  norm += std::pow(m_normal[i][j][0][l],2);
                for (int l = 0; l != 2; ++l)
                  m_normal[i][j][0][l] /= std::sqrt(norm);
              }
            else
              {
                for (int l = 0; l != 3; ++l)
                  norm += std::pow(m_normal[i][j][k][l],2);
                for (int l = 0; l != 3; ++l)
                  m_normal[i][j][k][l] /= std::sqrt(norm);
              }
          }
  }

  /// Load picture from file created with the png2txt script.
  void load (const char* inputFile) {
    std::stringstream fileName; fileName << inputFile;
    std::fstream in; in.open(fileName.str().c_str(), std::fstream::in);
    
    in >> m_lx  >> m_ly  >> m_lz;

    m_geom.resize(boost::extents[m_lx][m_ly][m_lz]);
    m_normal.resize(boost::extents[m_lx][m_ly][m_lz][3]);

    for (int k=0; k != m_lz; ++k) 
      for (int j=0; j != m_ly; ++j) 
        for (int i=0; i != m_lx; ++i) 
          {
            int value; in >> value;
            m_geom[i][j][k] = static_cast<node_type>(value);
          }

    in.close();
  }

  /// Save created geometry in file. 
  /// This file is the input for simulation.
  void save (const char* outputFile) {
    std::stringstream fileName; fileName << outputFile;
    std::fstream out; out.open(fileName.str().c_str(), std::fstream::out);
    out.precision(std::numeric_limits<double>::digits);

    out << m_lx << " " << m_ly << " " << m_lz << "\n";

    for (int i=0; i != m_lx; ++i) 
      for (int j=0; j != m_ly; ++j) 
        for (int k=0; k != m_lz; ++k) 
          if (m_geom[i][j][k] != Bound)
            out << m_geom[i][j][k]      << "\n";
          else
            if (m_lz == 1) 
              out << m_geom[i][j][k]      << " " 
                  << m_normal[i][j][k][0] << " " 
                  << m_normal[i][j][k][1] << "\n";
            else
              out << m_geom[i][j][k]      << " " 
                  << m_normal[i][j][k][0] << " " 
                  << m_normal[i][j][k][1] << " " 
                  << m_normal[i][j][k][2] << "\n";

    out.close();
  }

  /// Save created geometry in file. 
  /// This file is formated for the gnuplot software and is only do for geometry checking.
  void save_with_coord (const char* outputFile) {
    std::stringstream fileName; fileName << outputFile;
    std::fstream out; out.open(fileName.str().c_str(), std::fstream::out);
    out.precision(std::numeric_limits<double>::digits);

    // index 0 : Fluid
    for (int i=0; i != m_lx; ++i) 
      for (int j=0; j != m_ly; ++j) 
        for (int k=0; k != m_lz; ++k) 
          if (m_geom[i][j][k] == Fluid)
            if (m_lz == 1) 
              out << i  << " " 
                  << j  << "\n";
            else
              out << i << " " 
                  << j << " " 
                  << k << "\n";

    out << "\n\n";

    // index 1
    for (int i=0; i != m_lx; ++i) 
      for (int j=0; j != m_ly; ++j) 
        for (int k=0; k != m_lz; ++k) 
          if ((m_geom[i][j][k] == Solid))
            if (m_lz == 1) 
              out << i  << " " 
                  << j  << "\n";
            else
              out << i << " " 
                  << j << " " 
                  << k << "\n";

    out << "\n\n";
   
    // index 2 : Bound
    for (int i=0; i != m_lx; ++i) 
      for (int j=0; j != m_ly; ++j) 
        for (int k=0; k != m_lz; ++k) 
          if (m_geom[i][j][k] == Bound)
            if (m_lz == 1) 
              out << i  << " " 
                  << j  << "\n";
            else
              out << i << " " 
                  << j << " " 
                  << k << "\n"; 
    out << "\n\n";

    // index 3 : Normals
    for (int i=0; i != m_lx; ++i) 
      for (int j=0; j != m_ly; ++j) 
        for (int k=0; k != m_lz; ++k) 
          if (m_geom[i][j][k] == Bound)
            if (m_lz == 1) 
              out << i                    << " " 
                  << j                    << " " 
                  << m_normal[i][j][k][0] << " " 
                  << m_normal[i][j][k][1] << "\n";
            else
              out << i << " " 
                  << j << " " 
                  << k << " " 
                  << m_normal[i][j][k][0] << " " 
                  << m_normal[i][j][k][1] << " " 
                  << m_normal[i][j][k][2] << "\n";
  
    out << "\n\n";

    out.close();
  }

  /// Infos is:
  /// - Size of the geometry \f$ ( lx, ly, lz ) \f$.
  /// - The porosity \f$ \epsilon \f$ of the geometry, 
  ///   i.e. the ratio of the non-solid volume \f$ V_{fluid} \f$ (excluding boundary)
  ///   and the total volume (namely \f$ V_{total} = lx\,ly\,lz \f$). \n
  ///   Mathematicaly: \f$ \displaystyle \epsilon = \frac{V_{fluid}}{V_{total}}\f$
  /// \brief Provide informations about the geometry on the standard output.
  void infos () {
    std::cout << "Sizes = " 
              << m_lx << ", " << m_ly << ", " << m_lz 
              << "\n";
  
    int vol_fluid = 0;
    for (int i=0; i != m_lx; ++i) 
      for (int j=0; j != m_ly; ++j) 
        for (int k=0; k != m_lz; ++k) 
          if (m_geom[i][j][k] == Fluid) ++vol_fluid;

    std::cout << "Porosity = " 
              << (double)vol_fluid / (double)(m_lx * m_ly * m_lz) 
              << "\n";
  }

  void box () { // 2D box

    for (size_t i = 0 ; i != m_lx; ++i)
      {
        m_geom[i][0][0] = Solid; 
        m_geom[i][m_ly-1][0] = Solid;  
      }
 
    for (size_t i = 0 ; i != m_ly; ++i)
      {
        m_geom[0][i][0] = Solid;
        m_geom[m_lx-1][i][0] = Solid; 
      }
  }

private:
  boost::multi_array<node_type, 3> m_geom, m_geom_tmp;
  /// Boundary normals'.
  boost::multi_array<double, 4> m_normal;
  /// 
  size_t m_lx, m_ly, m_lz;
};

#endif /* _GEOMETRY_H_ */
