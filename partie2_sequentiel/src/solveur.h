/* solveur.h
   Produit scalaire, norme et BiCGStab. */

#ifndef SOLVEUR_H
#define SOLVEUR_H

/* (a, b) = somme des a[k]*b[k] */
double produit_scalaire(double *a, double *b, int n);

/* ||v|| = sqrt((v, v)) */
double norme(double *v, int n);

/* Type "fonction qui calcule y = A x" (x et y de taille n).
   param pointe vers les paramètres dont la fonction a besoin (Nx, Ny, dt, ...). */
typedef void (*matvec_t)(double *x, double *y, void *param);

/* Résout A x = b (taille n), retourne le nombre d'itérations */
int bicgstab(double *x, double *b, int n, matvec_t A, void *param,
             double eps, int kmax);

#endif
