/* solveur.c
   Résolution d'un système linéaire A x = b par BiCGStab.
   Le solveur ne connaît pas A : il reçoit une fonction qui calcule y = A x
   (pointeur de fonction), ce qui permet de le tester sur n'importe quelle matrice. */

#include <stdlib.h>
#include <math.h>
#include "solveur.h"


/* Produit scalaire : (a, b) = somme pour k = 0..n-1 de a[k]*b[k] */
double produit_scalaire(double *a, double *b, int n)
{
   double somme = 0.0;
   for (int k = 0; k < n; k++)
      somme += a[k] * b[k];
   return somme;
}


/* Norme euclidienne : ||v|| = sqrt((v, v)) */
double norme(double *v, int n)
{
   return sqrt(produit_scalaire(v, v, n));
}


/* BiCGStab pour A x = b.
   Entrée : x = point de départ, b = second membre, n = taille du système
            A = fonction qui calcule y = A x, param = ses paramètres (passés tels quels à A)
   Sortie : x = solution
   Retour : nombre d'itérations effectuées
   Critère d'arrêt (relatif) : ||r|| < eps * ||b||
   (indépendant de l'échelle du problème : multiplier b par 1000 ne change rien) */
int bicgstab(double *x, double *b, int n, matvec_t A, void *param,
             double eps, int kmax)
{
   int nb_iter = 0;

   /* b = 0 : la solution est x = 0 (évite un seuil nul, jamais atteint) */
   double norme_b = norme(b, n);
   if (norme_b == 0.0) {
      for (int i = 0; i < n; i++) x[i] = 0.0;
      return 0;
   }
   double tol = eps * norme_b;   /* seuil absolu équivalent */

   double *r         = (double*) calloc(n, sizeof(double));
   double *r_chapeau = (double*) calloc(n, sizeof(double));
   double *p         = (double*) calloc(n, sizeof(double));
   double *v         = (double*) calloc(n, sizeof(double));
   double *s         = (double*) calloc(n, sizeof(double));
   double *l         = (double*) calloc(n, sizeof(double));

   double alpha = 1.0, omega = 1.0;
   double rho   = 1.0, rho0  = 1.0;

   /* r = b - A*x */
   A(x, r, param);
   for (int i = 0; i < n; i++) {
      r[i]         = b[i] - r[i];
      r_chapeau[i] = r[i];
   }

   /* le point de départ est déjà solution (ex. : cas stationnaire convergé) */
   if (norme(r, n) < tol) {
      free(r); free(r_chapeau); free(p); free(v); free(s); free(l);
      return 0;
   }

   for (int k = 0; k < kmax; k++) {
      nb_iter++;

      rho = produit_scalaire(r_chapeau, r, n);
      if (fabs(rho) < 1e-20) break;

      double beta = (rho / rho0) * (alpha / omega);

      for (int i = 0; i < n; i++)
         p[i] = r[i] + beta * (p[i] - omega * v[i]);

      /* v = A*p */
      A(p, v, param);

      double denom = produit_scalaire(r_chapeau, v, n);
      if (fabs(denom) < 1e-20) break;

      alpha = rho / denom;

      for (int i = 0; i < n; i++)
         s[i] = r[i] - alpha * v[i];

      if (norme(s, n) < tol) {
         for (int i = 0; i < n; i++)
            x[i] += alpha * p[i];
         break;
      }

      /* l = A*s */
      A(s, l, param);

      double l_l = produit_scalaire(l, l, n);
      /* A s nul : on ne peut pas calculer omega, mais il faut quand même
         garder le demi-pas x + alpha p (dont le résidu est s) avant de sortir */
      if (l_l == 0.0) {
         for (int i = 0; i < n; i++)
            x[i] += alpha * p[i];
         break;
      }

      omega = produit_scalaire(l, s, n) / l_l;

      for (int i = 0; i < n; i++) {
         x[i] += alpha * p[i] + omega * s[i];
         r[i]  = s[i] - omega * l[i];
      }

      if (norme(r, n) < tol) break;

      rho0 = rho;
   }

   free(r); free(r_chapeau); free(p); free(v); free(s); free(l);
   return nb_iter;
}
