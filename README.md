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
