# Informazione posizionale nello splicing

Assignment A16, corso di Strumenti formali per la bioinformatica
Irene Iuorio, matricola NF22500381, gruppo BioBit

**Domanda:** l'informazione discriminante si concentra intorno alla giunzione?

L'esperimento misura dove si trova l'informazione in sequenze di DNA di 60
nucleotidi, in due modi: con l'entropia per posizione e con la F1 macro di un
classificatore addestrato su finestre centrali di 10, 20, 40 e 60 nucleotidi.

## Contenuto

| File | Cosa contiene |
|---|---|
| `report.pdf` | la relazione |
| `src/analisi.py` | tutto il codice, dalla lettura dei dati alle figure |
| `src/figura_frequenze.py` | la figura con le frequenze dei nucleotidi |
| `requirements.txt` | le versioni delle librerie usate |
| `data/` | il dataset originale scaricato da UCI |
| `results/profili_per_posizione.csv` | frequenze, entropia e informazione per classe e posizione |
| `results/risultati_finestre.csv` | F1 per finestra e per fold, fold raggruppati per voce GenBank |
| `results/risultati_fold_casuali.csv` | F1 macro per finestra e per fold, fold casuali |
| `results/figura1_profili.png` | profili per posizione |
| `results/figura2_finestre.png` | F1 per ampiezza della finestra |
| `results/figura_frequenze.png` | frequenza di A, C, G e T per posizione |
| `results/output_completo.txt` | tutto quello che lo script stampa |

## Dati

- **Dataset:** Molecular Biology (Splice-junction Gene Sequences), UCI Machine
  Learning Repository, <https://doi.org/10.24432/C5M888>
- **Licenza:** CC BY 4.0
- **Contenuto:** 3190 sequenze di 60 nucleotidi (767 EI, 768 IE, 1655 N)

I dati sono già nella cartella `data/`. Per scaricarli di nuovo: aprire la pagina
del dataset, premere *Download* ed estrarre i file in `data/`. Lo script legge
solo `data/splice.data`.

## Come rifare l'esperimento

Serve Python 3 (provato con Python 3.14). Dalla cartella del progetto:

```bash
pip install -r requirements.txt
python src/analisi.py > results/output_completo.txt
python src/figura_frequenze.py
```

Lo script impiega qualche minuto e riscrive i tre file CSV e le due figure. Il seme
casuale è fissato a 0.

## Cosa fa lo script

1. **Diagnosi:** conta duplicati, etichette in conflitto e simboli ambigui.
2. **Pulizia:** tiene una sola copia delle sequenze ripetute ed esclude le due righe
   con la stessa sequenza e etichette diverse. Restano 3004 sequenze.
3. **Codifica:** one-hot, con i simboli ambigui divisi fra le basi possibili.
4. **Profili:** frequenze ed entropia per posizione nelle tre classi.
5. **Classificazione:** regressione logistica su finestre di 10, 20, 40 e 60
   nucleotidi, con gli stessi 5 fold raggruppati per voce GenBank. Il parametro `C` è
   scelto solo sui dati di addestramento.
6. **Controlli:** regola fissa GT/AG, etichette mescolate 100 volte, fold casuali.
7. **Figure e numeri** riportati nella relazione.

## Risultato principale

| Finestra | F1 macro (media ± dev. standard sui 5 fold) |
|---|---|
| 10 nt | 0,9425 ± 0,0132 |
| 20 nt | 0,9472 ± 0,0120 |
| 40 nt | 0,9524 ± 0,0093 |
| 60 nt | 0,9511 ± 0,0074 |

L'informazione è concentrata intorno alla giunzione, ma in modo diverso nei due siti:
per raccoglierne il 90% servono 20 nucleotidi nel donatore (EI) e 34 nell'accettore
(IE).
