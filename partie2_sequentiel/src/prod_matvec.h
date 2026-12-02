/* prod_matvec.h
   Le schéma : produit matrice-vecteur y = A x (sans stocker la matrice)
   et second membre b. */

#ifndef PROD_MATVEC_H
#define PROD_MATVEC_H

/* Paramètres de la matrice du schéma (regroupés pour être passés à BiCGStab) */
typedef struct {
   int Nx, Ny;
   double dt, dx, dy, D;
} param_schema;

/* y = A x */
void produit_matrice_vecteur(double *x, double *y, int Nx, int Ny,
                             double dt, double dx, double dy, double D);

/* Même produit, au format attendu par bicgstab (param pointe vers un param_schema) */
void matvec_schema(double *x, double *y, void *param);

/* Second membre du système linéaire à l'instant t = t^{n+1} */
void second_membre(double *b, double *u, double t, int Nx, int Ny, double dx, double dy,
                   double Lx, double Ly, double D, double dt, int cas);

#endif
