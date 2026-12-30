#include <ctype.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef enum {
    MODALITA_CERCHIO = 0,
    MODALITA_ASSENTE,
    MODALITA_INSEGUI_BRANCO,
    MODALITA_INSEGUI_DEBOLE
} ModalitaPredatore;

typedef struct {
    int numeroElementi;
    int passiMisurati;
    int passiRiscaldamento; // Passi iniziali esclusi dal cronometro
    float passoTempo;       // Delta t
    float larghezzaMondo;
    float altezzaMondo;
    float raggioVicini;     // Raggio entro cui si osservano i compagni
    float raggioDistanza;   // Raggio minimo per evitare sovrapposizioni
    float raggioPredatore;  // Raggio entro cui si scappa dal predatore
    float pesoDistanza;     // Peso della spinta di allontanamento
    float pesoAllineamento; // Peso della spinta ad allineare la velocita
    float pesoCoesione;     // Peso della spinta verso il centro del gruppo
    float pesoPredatore;    // Peso della fuga dal predatore
    float velocitaMassima;
    float sterzataMassima;
    bool usaPredatore;
    unsigned int seme;      // Seme per il rand per confrontare prestazioni
} ParametriSimulazione;

static void usage(const char *nomeProgramma) {
    fprintf(stderr, "Uso: %s [numeroElementi] [passiMisurati] [modalitaPredatore]\n", nomeProgramma);
    fprintf(stderr, "  numeroElementi:    intero positivo (default: 1000)\n");
    fprintf(stderr, "  passiMisurati:     intero positivo (default: 100)\n");
    fprintf(stderr, "  modalitaPredatore: cerchio | assente | inseguiBranco | inseguiDebole (default: cerchio)\n");
}

static inline float diffToroidale(float delta, float dimensione) {
    float mezza = 0.5f * dimensione;
    if (delta > mezza) delta -= dimensione;
    if (delta < -mezza) delta += dimensione;
    return delta;
}

static inline float avvolgiSingola(float coord, float dimensione) {
    coord = fmodf(coord, dimensione);
    if (coord < 0.0f) {
        coord += dimensione;
    }
    if (coord >= dimensione) {
        coord = 0.0f;
    }
    return coord;
}

static void limitaVettore(float *vx, float *vy, float massimo) {
    float normaQuadra = (*vx) * (*vx) + (*vy) * (*vy);
    float massimoQuadro = massimo * massimo;
    if (normaQuadra > massimoQuadro && normaQuadra > 1e-12f) { // Evita divisioni per zero
        float norma = sqrtf(normaQuadra);                  // Lunghezza reale del vettore
        float fattore = massimo / norma;                    // Rapporto di scala per rientrare nel limite
        *vx = (*vx) * fattore;
        *vy = (*vy) * fattore;
    }
}

static void scambiaPuntatori(float **a, float **b) {
    float *temp = *a;
    *a = *b;
    *b = temp;
}

static void avvolgiCoordinate(float *x, float *y, float larghezzaMondo, float altezzaMondo) {
    *x = avvolgiSingola(*x, larghezzaMondo);
    *y = avvolgiSingola(*y, altezzaMondo);
}

static void aggiornaPredatore(
    ModalitaPredatore modalita,
    int passoGlobale,
    int numeroElementi,
    const float *posXCurr,
    const float *posYCurr,
    float larghezzaMondo,
    float altezzaMondo,
    float *predatoreX,
    float *predatoreY,
    bool *usaPredatore
) {
    if (modalita == MODALITA_ASSENTE) {
        *usaPredatore = false;
        return;
    }
    *usaPredatore = true;
    if (modalita == MODALITA_CERCHIO) {
        float angolo = (float)passoGlobale * 0.1f;
        *predatoreX = avvolgiSingola(larghezzaMondo * 0.5f + 20.0f * cosf(angolo), larghezzaMondo);
        *predatoreY = avvolgiSingola(altezzaMondo * 0.5f + 20.0f * sinf(angolo), altezzaMondo);
        return;
    }
    float bersaglioX = *predatoreX;
    float bersaglioY = *predatoreY;
    if (modalita == MODALITA_INSEGUI_BRANCO) {
        double sommaX = 0.0;
        double sommaY = 0.0;
        for (int i = 0; i < numeroElementi; ++i) {
            sommaX += (double)posXCurr[i];
            sommaY += (double)posYCurr[i];
        }
        bersaglioX = (float)(sommaX / (double)numeroElementi);
        bersaglioY = (float)(sommaY / (double)numeroElementi);
    } else if (modalita == MODALITA_INSEGUI_DEBOLE) {
        int idxBersaglio = rand() % numeroElementi;
        bersaglioX = posXCurr[idxBersaglio];
        bersaglioY = posYCurr[idxBersaglio];
    }
    float dx = diffToroidale(bersaglioX - (*predatoreX), larghezzaMondo);
    float dy = diffToroidale(bersaglioY - (*predatoreY), altezzaMondo);
    limitaVettore(&dx, &dy, 1.5f);
    *predatoreX += dx;
    *predatoreY += dy;
    avvolgiCoordinate(predatoreX, predatoreY, larghezzaMondo, altezzaMondo);
}

static void passoSimulazioneCpu(
    const float *posXIn,
    const float *posYIn,
    const float *velXIn,
    const float *velYIn,
    float *posXOut,
    float *posYOut,
    float *velXOut,
    float *velYOut,
    float predatoreX,
    float predatoreY,
    const ParametriSimulazione *p
) {
    int n = p->numeroElementi;                              // Numero di elementi
    float rViciniQ = p->raggioVicini * p->raggioVicini;     // Raggio vicini al quadrato
    float rDistanzaQ = p->raggioDistanza * p->raggioDistanza; // Raggio distanza al quadrato
    float rPredatoreQ = p->raggioPredatore * p->raggioPredatore; // Raggio predatore al quadrato

    for (int i = 0; i < n; ++i) {
        float px = posXIn[i]; // Posizione x attuale dell'elemento i
        float py = posYIn[i]; // Posizione y attuale dell'elemento i
        float vx = velXIn[i]; // Velocita x attuale dell'elemento i
        float vy = velYIn[i]; // Velocita y attuale dell'elemento i

        float sommaDistX = 0.0f; // Accumulo x per separazione
        float sommaDistY = 0.0f; // Accumulo y per separazione
        float sommaVelX = 0.0f;  // Accumulo x velocita dei vicini
        float sommaVelY = 0.0f;  // Accumulo y velocita dei vicini
        float sommaPosX = 0.0f;  // Accumulo x differenze relative per coesione
        float sommaPosY = 0.0f;  // Accumulo y differenze relative per coesione
        int contaVicini = 0;     // Compagni nel raggio vicini
        int contaStretti = 0;    // Compagni troppo vicini

        for (int j = 0; j < n; ++j) {
            if (i == j) continue; // Evita il confronto con se stesso
            float dx = diffToroidale(posXIn[j] - px, p->larghezzaMondo);
            float dy = diffToroidale(posYIn[j] - py, p->altezzaMondo);
            float distQ = dx * dx + dy * dy; // Distanza minima al quadrato tra i e j sul toro
            if (distQ < rViciniQ && distQ > 1e-12f) {
                sommaVelX += velXIn[j];
                sommaVelY += velYIn[j];
                sommaPosX += dx;
                sommaPosY += dy;
                contaVicini++;
                if (distQ < rDistanzaQ) {
                    float invDistQ = 1.0f / distQ; // Peso inverso per repulsione
                    sommaDistX -= dx * invDistQ;
                    sommaDistY -= dy * invDistQ;
                    contaStretti++;
                }
            }
        }

        float sterzoX = 0.0f; // Correzione x alla velocita
        float sterzoY = 0.0f; // Correzione y alla velocita

        if (contaStretti > 0) {
            float mediaDx = sommaDistX / (float)contaStretti;
            float mediaDy = sommaDistY / (float)contaStretti;
            sterzoX += mediaDx * p->pesoDistanza;
            sterzoY += mediaDy * p->pesoDistanza;
        }

        if (contaVicini > 0) {
            float mediaVx = sommaVelX / (float)contaVicini;
            float mediaVy = sommaVelY / (float)contaVicini;
            float mediaRelX = sommaPosX / (float)contaVicini;
            float mediaRelY = sommaPosY / (float)contaVicini;
            sterzoX += (mediaVx - vx) * p->pesoAllineamento;
            sterzoY += (mediaVy - vy) * p->pesoAllineamento;
            sterzoX += mediaRelX * p->pesoCoesione;
            sterzoY += mediaRelY * p->pesoCoesione;
        }

        if (p->usaPredatore) {
            float fugaX = diffToroidale(px - predatoreX, p->larghezzaMondo);
            float fugaY = diffToroidale(py - predatoreY, p->altezzaMondo);
            float distPredQ = fugaX * fugaX + fugaY * fugaY; // Distanza minima al quadrato dal predatore
            if (distPredQ < rPredatoreQ && distPredQ > 1e-12f) {
                float invDist = 1.0f / sqrtf(distPredQ); // Normalizzazione vettore fuga
                sterzoX += fugaX * invDist * p->pesoPredatore;
                sterzoY += fugaY * invDist * p->pesoPredatore;
            }
        }

        limitaVettore(&sterzoX, &sterzoY, p->sterzataMassima);
        vx += sterzoX;
        vy += sterzoY;
        limitaVettore(&vx, &vy, p->velocitaMassima);

        px += vx * p->passoTempo;
        py += vy * p->passoTempo;

        avvolgiCoordinate(&px, &py, p->larghezzaMondo, p->altezzaMondo);

        posXOut[i] = px;
        posYOut[i] = py;
        velXOut[i] = vx;
        velYOut[i] = vy;
    }
}

static double tempoMsAdesso(void) {
#if defined(CLOCK_MONOTONIC)
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1e6;
#else
    return (double)clock() * 1000.0 / (double)CLOCKS_PER_SEC;
#endif
}

int main(int argc, char **argv) {
    ParametriSimulazione p;
    p.numeroElementi = 1000;
    p.passiMisurati = 100;
    p.passiRiscaldamento = 5;
    p.passoTempo = 0.05f;
    p.larghezzaMondo = 100.0f;
    p.altezzaMondo = 100.0f;
    p.raggioVicini = 8.0f;
    p.raggioDistanza = 2.5f;
    p.raggioPredatore = 14.0f;
    p.pesoDistanza = 1.8f;
    p.pesoAllineamento = 1.0f;
    p.pesoCoesione = 1.0f;
    p.pesoPredatore = 3.0f;
    p.velocitaMassima = 8.0f;
    p.sterzataMassima = 0.5f;
    p.usaPredatore = true;
    p.seme = 42u;

    ModalitaPredatore modalita = MODALITA_ASSENTE;

    if (argc > 4) {
        usage(argv[0]);
        return 1;
    }
    if (argc >= 2) {
        if (argv[1][0] == '\0') {
            usage(argv[0]);
            return 1;
        }
        for (int i = 0; argv[1][i] != '\0'; ++i) {
            if (!isdigit((unsigned char)argv[1][i])) {
                usage(argv[0]);
                return 1;
            }
        }
        int val = atoi(argv[1]);
        if (val <= 0) {
            usage(argv[0]);
            return 1;
        }
        p.numeroElementi = val;
    }
    if (argc >= 3) {
        if (argv[2][0] == '\0') {
            usage(argv[0]);
            return 1;
        }
        for (int i = 0; argv[2][i] != '\0'; ++i) {
            if (!isdigit((unsigned char)argv[2][i])) {
                usage(argv[0]);
                return 1;
            }
        }
        int val = atoi(argv[2]);
        if (val <= 0) {
            usage(argv[0]);
            return 1;
        }
        p.passiMisurati = val;
    }
    if (argc >= 4) {
        if (strcmp(argv[3], "cerchio") == 0) modalita = MODALITA_CERCHIO;
        else if (strcmp(argv[3], "assente") == 0) modalita = MODALITA_ASSENTE;
        else if (strcmp(argv[3], "inseguiBranco") == 0) modalita = MODALITA_INSEGUI_BRANCO;
        else if (strcmp(argv[3], "inseguiDebole") == 0) modalita = MODALITA_INSEGUI_DEBOLE;
        else {
            usage(argv[0]);
            return 1;
        }
    }

    size_t byteArray = (size_t)p.numeroElementi * sizeof(float);

    float *posXCurr = (float *)malloc(byteArray);
    float *posYCurr = (float *)malloc(byteArray);
    float *velXCurr = (float *)malloc(byteArray);
    float *velYCurr = (float *)malloc(byteArray);

    float *posXNext = (float *)malloc(byteArray);
    float *posYNext = (float *)malloc(byteArray);
    float *velXNext = (float *)malloc(byteArray);
    float *velYNext = (float *)malloc(byteArray);

    if (!posXCurr || !posYCurr || !velXCurr || !velYCurr ||
        !posXNext || !posYNext || !velXNext || !velYNext) {
        fprintf(stderr, "Errore di allocazione memoria.\n");
        free(posXCurr); free(posYCurr); free(velXCurr); free(velYCurr);
        free(posXNext); free(posYNext); free(velXNext); free(velYNext);
        return 1;
    }

    srand(p.seme);
    for (int i = 0; i < p.numeroElementi; ++i) {
        float rx = (float)rand() / (float)RAND_MAX;
        float ry = (float)rand() / (float)RAND_MAX;
        float rvx = (float)rand() / (float)RAND_MAX;
        float rvy = (float)rand() / (float)RAND_MAX;
        posXCurr[i] = rx * p.larghezzaMondo;
        posYCurr[i] = ry * p.altezzaMondo;
        velXCurr[i] = (rvx * 4.0f) - 2.0f;
        velYCurr[i] = (rvy * 4.0f) - 2.0f;
    }

    float predatoreX = p.larghezzaMondo * 0.5f;
    float predatoreY = p.altezzaMondo * 0.5f;

    for (int s = 0; s < p.passiRiscaldamento; ++s) {
        aggiornaPredatore(
            modalita, s, p.numeroElementi, posXCurr, posYCurr,
            p.larghezzaMondo, p.altezzaMondo, &predatoreX, &predatoreY, &p.usaPredatore
        );
        passoSimulazioneCpu(
            posXCurr, posYCurr, velXCurr, velYCurr,
            posXNext, posYNext, velXNext, velYNext,
            predatoreX, predatoreY, &p
        );
        scambiaPuntatori(&posXCurr, &posXNext);
        scambiaPuntatori(&posYCurr, &posYNext);
        scambiaPuntatori(&velXCurr, &velXNext);
        scambiaPuntatori(&velYCurr, &velYNext);
    }

    double inizioMs = tempoMsAdesso();
    for (int s = 0; s < p.passiMisurati; ++s) {
        int passoGlobale = s + p.passiRiscaldamento;
        aggiornaPredatore(
            modalita, passoGlobale, p.numeroElementi, posXCurr, posYCurr,
            p.larghezzaMondo, p.altezzaMondo, &predatoreX, &predatoreY, &p.usaPredatore
        );
        passoSimulazioneCpu(
            posXCurr, posYCurr, velXCurr, velYCurr,
            posXNext, posYNext, velXNext, velYNext,
            predatoreX, predatoreY, &p
        );
        scambiaPuntatori(&posXCurr, &posXNext);
        scambiaPuntatori(&posYCurr, &posYNext);
        scambiaPuntatori(&velXCurr, &velXNext);
        scambiaPuntatori(&velYCurr, &velYNext);
    }
    double fineMs = tempoMsAdesso();

    double totaleMs = fineMs - inizioMs;
    double mediaPassoMs = totaleMs / (double)p.passiMisurati;

    printf("CPU_STORMO N=%d passi=%d totaleMs=%.3f mediaPassoMs=%.3f checkPos0=(%.3f,%.3f)\n",
           p.numeroElementi, p.passiMisurati, totaleMs, mediaPassoMs, posXCurr[0], posYCurr[0]);

    free(posXCurr); free(posYCurr); free(velXCurr); free(velYCurr);
    free(posXNext); free(posYNext); free(velXNext); free(velYNext);
    return 0;
}
