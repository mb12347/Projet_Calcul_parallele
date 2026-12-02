/* test_bicgstab.c
   Validation de BiCGStab, indépendamment du schéma.

   A = tridiag(-1, 2, -1), b = (1, 0, ..., 0, 1)
   -> solution exacte x = (1, ..., 1)
   (chaque ligne intérieure donne -1 + 2 - 1 = 0, les deux extrémités 2 - 1 = 1)

   Compilation et exécution : make test */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "solveur.h"


/* y = tridiag(-1, 2, -1) x ; param pointe vers la taille n */
void matvec_tridiag(double *x, double *y, void *param)
{
   int n = *(int*) param;
   for (int i = 0; i < n; i++) {
      y[i] = 2.0 * x[i];
      if (i > 0)     y[i] -= x[i-1];
      if (i < n-1)   y[i] -= x[i+1];
   }
}


/* Résout A x = b à partir de x = 0 et affiche itérations, résidu relatif et erreur */
void verifier(const char *nom, int n, matvec_t A, void *param, double *b, double *x_ex)
{
   double *x = (double*) calloc(n, sizeof(double));
   double *r = (double*) malloc(n * sizeof(double));

   int nb_iter = bicgstab(x, b, n, A, param, 1e-10, 10000);

   A(x, r, param);                                   /* r = b - A x */
   double erreur = 0.0;
   for (int k = 0; k < n; k++) {
      r[k] = b[k] - r[k];
      erreur = fmax(erreur, fabs(x[k] - x_ex[k]));
   }

   printf("%-32s n = %6d | iterations = %5d | ||b-Ax||/||b|| = %.2e | max|x - x_ex| = %.2e\n",
          nom, n, nb_iter, norme(r, n) / norme(b, n), erreur);

   free(x); free(r);
}


int main(void)
{
   int tailles[] = {10, 100, 1000};
   for (int t = 0; t < 3; t++) {
      int n = tailles[t];
      double *b    = (double*) calloc(n, sizeof(double));
      double *x_ex = (double*) malloc(n * sizeof(double));
      for (int k = 0; k < n; k++) x_ex[k] = 1.0;
      b[0] = 1.0;  b[n-1] = 1.0;                      /* b = (1, 0, ..., 0, 1) */

      verifier("tridiag(-1,2,-1), x = 1", n, matvec_tridiag, &n, b, x_ex);
      free(b); free(x_ex);
   }

   return 0;
}
