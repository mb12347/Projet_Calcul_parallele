/* main.c
   Partie II - version séquentielle

   Résolution de   du/dt - D Lap(u) = f   sur [0,Lx] x [0,Ly]
                   u = g sur Gamma0,  u = h sur Gamma1
   Différences finies centrées + Euler implicite.
   Système linéaire résolu par BiCGStab, sans stocker la matrice.

   Conventions :
   - Nx x Ny points INTÉRIEURS (les points du bord ne sont pas des inconnues)
   - dx = Lx/(Nx+1),  dy = Ly/(Ny+1)
   - point (i,j), i = 0..Nx-1, j = 0..Ny-1 :  x = (i+1)*dx,  y = (j+1)*dy
   - numéro global k = i + j*Nx, vecteurs de taille N = Nx*Ny
   - Gamma0 = bords y = 0 et y = Ly (côtés "a" de la figure) -> u = g
     Gamma1 = bords x = 0 et x = Lx (côtés "b" de la figure) -> u = h
     (à vérifier sur l'énoncé)

   Fichier de paramètres (valeurs dans cet ordre, sans commentaire dans le fichier) :
      Nx Ny
      Lx Ly
      D
      dt tfinal
      cas          (1, 2 : stationnaires ; 3 : instationnaire)
      eps kmax     (tolérance et nombre max d'itérations de BiCGStab)

   Compilation (depuis partie2_sequentiel) : make
   Exécution   (depuis partie2_sequentiel) : ./sequentiel parametres.txt
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "fonctions.h"
#include "prod_matvec.h"
#include "solveur.h"

/* Cas stationnaires (1 et 2) : on arrête la boucle en temps quand u ne bouge plus,
   c'est-à-dire quand  ||u^{n+1} - u^n|| / (dt ||u^{n+1}||) < TOL_STAT.
   (u^{n+1} - u^n)/dt approche du/dt : le critère ne dépend donc pas de dt.
   Doit rester au-dessus de la tolérance eps de BiCGStab, sinon le bruit du solveur
   empêche le critère d'être atteint. tfinal reste une borne maximale. */
#define TOL_STAT 1e-8


/* Lit les paramètres dans le fichier nom_fichier (ordre : voir en tête du fichier).
   Les arguments sont des pointeurs : on écrit dans *Nx, *Ny, ... */
void lecture_parametres(const char *nom_fichier, int *Nx, int *Ny, double *Lx, double *Ly,
                        double *D, double *dt, double *tfinal, int *cas, double *eps, int *kmax)
{
   FILE *f = fopen(nom_fichier, "r");
   if (f == NULL) {
      fprintf(stderr, "Erreur : impossible d'ouvrir le fichier %s\n", nom_fichier);
      exit(1);
   }

   /* fscanf renvoie le nombre de valeurs lues : on doit en lire 10 */
   if (fscanf(f, "%d %d %lf %lf %lf %lf %lf %d %lf %d",
              Nx, Ny, Lx, Ly, D, dt, tfinal, cas, eps, kmax) != 10) {
      fprintf(stderr, "Erreur : format du fichier %s incorrect\n", nom_fichier);
      fclose(f);
      exit(1);
   }

   fclose(f);
}


/* Écrit la solution dans le fichier nom_fichier : une ligne "x y u" par point intérieur,
   avec une ligne vide après chaque ligne j (format attendu par gnuplot) :
      gnuplot> splot 'solution.dat' w l */
void ecriture_solution(const char *nom_fichier, double *u, int Nx, int Ny, double dx, double dy)
{
   int i, j;
   FILE *f = fopen(nom_fichier, "w");
   if (f == NULL) {
      fprintf(stderr, "Erreur : impossible d'ouvrir le fichier %s\n", nom_fichier);
      exit(1);
   }

   for (j = 0; j < Ny; j++) {
      for (i = 0; i < Nx; i++)
         fprintf(f, "%f %f %e\n", (i+1)*dx, (j+1)*dy, u[i + j*Nx]);
      fprintf(f, "\n");   /* ligne vide entre deux lignes j (pour gnuplot) */
   }

   fclose(f);
}


/* Ajoute une ligne "dx dy dt Nx Ny nb_pas erreur" à la fin de nom_fichier
   (mode "a" : chaque exécution ajoute une ligne, on accumule les maillages).
   Si le fichier n'existe pas encore, on écrit d'abord une ligne d'en-tête.
   Courbe de convergence ensuite avec gnuplot, par exemple :
      gnuplot> set logscale xy
      gnuplot> plot 'erreur_cas2.dat' using 1:7 w lp, x**2 */
void ecriture_erreur(const char *nom_fichier, double dx, double dy, double dt,
                     int Nx, int Ny, int nb_pas, double erreur)
{
   FILE *f = fopen(nom_fichier, "r");
   int nouveau = (f == NULL);
   if (f != NULL) fclose(f);

   f = fopen(nom_fichier, "a");
   if (f == NULL) {
      fprintf(stderr, "Erreur : impossible d'ouvrir le fichier %s\n", nom_fichier);
      exit(1);
   }

   if (nouveau)
      fprintf(f, "# dx dy dt Nx Ny nb_pas erreur_max\n");
   fprintf(f, "%e %e %e %d %d %d %e\n", dx, dy, dt, Nx, Ny, nb_pas, erreur);

   fclose(f);
}


int main(int argc, char **argv)
{
   /* Paramètres lus dans le fichier
      (initialisés à 0 : tant que lecture_parametres n'est pas codée, la boucle ne tourne pas) */
   int Nx = 0, Ny = 0, cas = 0, kmax = 0;
   double Lx = 0.0, Ly = 0.0, D = 0.0, dt = 0.0, tfinal = 0.0, eps = 0.0;

   /* Grandeurs calculées */
   int N = 0, nb_pas = 0, n, nb_iter;
   double dx = 0.0, dy = 0.0, t = 0.0;
   double *u, *b, *u_old;
   double variation = 0.0;
   clock_t debut, fin;


   /* ---------- 1. Lecture des paramètres ---------- */
   if (argc > 1)
      lecture_parametres(argv[1], &Nx, &Ny, &Lx, &Ly, &D, &dt, &tfinal, &cas, &eps, &kmax);
   else
      lecture_parametres("parametres.txt", &Nx, &Ny, &Lx, &Ly, &D, &dt, &tfinal, &cas, &eps, &kmax);


   /* ---------- 2. Discrétisation ---------- */
   dx = Lx / (Nx + 1);
   dy = Ly / (Ny + 1);
   N = Nx * Ny;
   nb_pas = (int)(tfinal / dt + 0.5);  /* arrondi à l'entier le plus proche */

   printf("Nx = %d, Ny = %d, dt = %g, tfinal = %g, cas = %d\n", Nx, Ny, dt, tfinal, cas);


   /* ---------- 3. Allocations ---------- */
   /* calloc met tout à 0 : condition initiale u^0 = 0 */
   u = (double*) calloc(N, sizeof(double));
   b = (double*) calloc(N, sizeof(double));
   u_old = (double*) calloc(N, sizeof(double));   /* copie de u^n (critère d'arrêt) */


   /* ---------- 4. Boucle en temps ---------- */
   /* À chaque pas : on construit b à partir de u^n, puis BiCGStab remplace u^n par u^{n+1}
      (u^n sert de point de départ à BiCGStab).

      Cas stationnaires (1 et 2) : on s'arrête quand u ne bouge plus (voir TOL_STAT),
      ou à tfinal si ce n'est pas atteint avant. */
   param_schema param = {Nx, Ny, dt, dx, dy, D};   /* paramètres de la matrice A */

   debut = clock();
   for (n = 1; n <= nb_pas; n++) {
      t = n*dt;
      for (int k = 0; k < N; k++) u_old[k] = u[k];  /* on garde u^n */

      second_membre(b, u, t, Nx, Ny, dx, dy, Lx, Ly, D, dt, cas);
      nb_iter = bicgstab(u, b, N, matvec_schema, &param, eps, kmax);

      /* variation relative ||u^{n+1} - u^n|| / (dt ||u^{n+1}||) */
      double diff = 0.0, nu = 0.0;
      for (int k = 0; k < N; k++) {
         diff += (u[k] - u_old[k]) * (u[k] - u_old[k]);
         nu   += u[k] * u[k];
      }
      variation = (nu > 0.0) ? sqrt(diff / nu) / dt : 0.0;

      printf("pas %d, t = %f, iterations BiCGStab = %d, variation = %.2e\n",
             n, t, nb_iter, variation);

      if ((cas == 1 || cas == 2) && variation < TOL_STAT) {
         printf("Etat stationnaire atteint a t = %f (pas %d)\n", t, n);
         break;
      }
   }
   if ((cas == 1 || cas == 2) && variation >= TOL_STAT)
      printf("Attention : etat stationnaire non atteint a tfinal = %g\n", tfinal);
   fin = clock();


   /* ---------- 5. Résultats ---------- */
   printf("Temps de calcul : %f s\n", (double)(fin - debut) / CLOCKS_PER_SEC);

   ecriture_solution("solution.dat", u, Nx, Ny, dx, dy);

   if (cas == 1 || cas == 2) {
      double erreur = erreur_max(u, Nx, Ny, dx, dy, cas);
      char nom_erreur[64];
      printf("Erreur max = %e\n", erreur);
      sprintf(nom_erreur, "erreur_cas%d.dat", cas);
      ecriture_erreur(nom_erreur, dx, dy, dt, Nx, Ny, (n <= nb_pas) ? n : nb_pas, erreur);
   }


   /* ---------- 6. Libérations ---------- */
   free(u);
   free(b);
   free(u_old);

   return 0;
}
