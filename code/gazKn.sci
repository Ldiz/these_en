//========================================================
// Fichier  : Gaz_Kn.sci
// Language : Scilab.
//
// Résolution de l'equation Boltzmann 1D sans collision.
//========================================================
clear;

//*** Function feq()
//*** Fonction de distribution d'équilibre.
// Liste des arguments :
// Mi : Moments de f.
//      - M0 : Densité.
//      - M1 : Impulsion.
//      - M2 : Energie totale.
// ci : Noeuds des l'espace des vitesses.
// wi : Poids de la quadrature.
function [fi] = feq(M0,M1,M2,cw)
  rho = M0; 
  u = M1./rho;
  theta = (M2 - (u.^2)./rho)./rho;
  
  // feq pour N=2
  deff( '[y] = maxwellienne(c)', ...
        '[y] = rho.*(1.+ c*u + (c*u)^2/2. + (theta-1)*(c^2-1)/2. -u^2/2.)');

  for i= 1:length(cw(1,:)),
    fi(:,i) = cw(2,i).*maxwellienne(cw(1,i));
  end;
endfunction

//******************************************************
// Initialisation             
//******************************************************

// Définition des paramètres de la simulation 
// Mi0  : Moments initiaux
//      - M00 : Densité.
//      - M10 : Impulsion.
//      - M20 : Energie totale.
// tau : Temps de relaxation vers l'équilibre.
// Nx  : Nombre de noeuds en configurations.
// L   : Longueur de l'espace des configuration.
// x : Variable de configurations (position).
// Nv  : Nombre de noeuds en vitesses.  
// k   : Variable de Fourier.
// k0  : Vecteur d'onde du mode fondamantal.
// dt  : Pas de temps.
// Tf  : Temps discret final.

Nv = 9;
//*** Quadrature de G-H.
exec("GaussHermite.sci");
// Quadrature "pure"
cw = [racines(hermite(Nv))' ; poids(hermite(Nv))'];

// Quadrature composite
// cw = [[racines(hermite(Nv-1)); racines(hermite(Nv))]' ; ...
// [poids(hermite(Nv-1))./2;poids(hermite(Nv))./2]'];
// Nv=2*Nv-1;

L  = 50; 
Nx = 2^8;  
x  = L*[1:Nx]'/Nx; 
dx = L/Nx; 
k0 = 2*%pi/L;
k  = k0*[-[0:Nx/2],[Nx/2-1:-1:1]]';
Tf = Nx/2;
dt = (L/Nx)/(cw(1,length(cw(1,:)))); // Condition CFL (dx/dt = c_{max})

// ** Definition des moments initiaux ** //

//=== Densité initiale (M0 = rho).
// Densité de référence :
rho0  = 1.; 
// Perturbation gaussienne d'amplitude alpha de la densité initiale :
alpha = .01; M0 = rho0 * (1. + alpha.*exp(-((x-L/2).^2)/(2))); 

//=== Impulsion initiale (M1 = rho*u0).
u0 = .0; // Vitesse initiale
M1 = M0.*u0;

//=== Energie totale initiale (M2 = D*rho*theta + rho*u^2)
theta0 = 1.; // "Température" de référence (imposée à 1 du fait de la quadrature)
M2 = M0*theta0 + (M1.^2)./M0;

//****************************************
// Simulation
//****************************************

// Initialisation de la fonction de distribution.
f = feq(M0,M1,M2,cw);

// Boucle principale.
for t = 1:Tf,
  // Transport //
  for i=1:Nv, 
    fk(:,i) = fft(f(:,i));
    f(:,i)  = real(ifft(fk(:,i).*exp(%i*k*cw(1,i)*dt)));
  end;  
end; // Fin de la boucle principale.
