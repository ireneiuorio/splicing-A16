Last login: Sun Dec 27 23:07:42 on ttys000
(base) ireneiuorio@MacBook-Pro-di-Irene ~ % >....                               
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

zsh: parse error near `|'
(base) ireneiuorio@MacBook-Pro-di-Irene ~ % cd ~/progetto-A16
grep -n "report.pdf\|src/\|data/" README.md
pbcopy < README.md
16:| `report.pdf` | la relazione |
17:| `src/analisi.py` | tutto il codice, dalla lettura dei dati alle figure |
18:| `src/figura_frequenze.py` | la figura con le frequenze dei nucleotidi |
20:| `data/` | il dataset originale scaricato da UCI |
36:I dati sono già nella cartella `data/`. Per scaricarli di nuovo: aprire la pagina
37:del dataset, premere *Download* ed estrarre i file in `data/`. Lo script legge
38:solo `data/splice.data`.
46:python src/analisi.py > results/output_completo.txt
47:python src/figura_frequenze.py
(base) ireneiuorio@MacBook-Pro-di-Irene progetto-A16 % 
