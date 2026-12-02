# Makefile - Partie II, version sequentielle
#
# Compilation : make
# Execution   : ./sequentiel parametres.txt
# Test BiCGStab: make test
# Nettoyage   : make clean

CC     = gcc
CFLAGS = -O2 -Wall
LDLIBS = -lm

EXE = sequentiel
SRC = src/main.c src/fonctions.c src/prod_matvec.c src/solveur.c
HDR = src/fonctions.h src/prod_matvec.h src/solveur.h

# On recompile tout des qu un .c ou un .h change (pas de fichiers .o intermediaires)
$(EXE): $(SRC) $(HDR)
	$(CC) $(CFLAGS) -o $(EXE) $(SRC) $(LDLIBS)

# Test du solveur seul (src/test_bicgstab.c remplace main.c)
TEST_SRC = src/test_bicgstab.c src/solveur.c

test_bicgstab: $(TEST_SRC) src/solveur.h
	$(CC) $(CFLAGS) -o test_bicgstab $(TEST_SRC) $(LDLIBS)

test: test_bicgstab
	./test_bicgstab

clean:
	rm -f $(EXE) test_bicgstab solution.dat

.PHONY: clean test
