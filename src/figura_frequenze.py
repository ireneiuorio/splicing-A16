"""Frequenza di A, C, G e T in ogni posizione, un pannello per classe."""
import matplotlib.pyplot as plt
import pandas as pd

CLASSI = {
    "EI": "EI (donatore), n = 679",
    "IE": "IE (accettore), n = 672",
    "N": "N (non-sito), n = 1653",
}

# colore, tratto e spessore di ogni nucleotide
STILI = {
    "A": ("#4A0A2B", "-.", 1.4),
    "C": ("#AD1457", "--", 1.5),
    "G": ("#EC407A", "-", 1.8),
    "T": ("#8C7A82", ":", 1.8),
}


def accosta(p):
    # la posizione 0 non esiste: la giunzione cade a x = 0
    return p + 0.5 if p < 0 else p - 0.5


def figura_frequenze(percorso_csv, percorso_png):
    # la classe "N" resta testo e non diventa un valore mancante
    profili = pd.read_csv(percorso_csv, keep_default_na=False)

    fig, assi = plt.subplots(3, 1, figsize=(6.2, 6.0), sharex=True, sharey=True)

    for ax, (classe, titolo) in zip(assi, CLASSI.items()):
        dati = profili[profili["classe"] == classe].sort_values("posizione")
        x = dati["posizione"].apply(accosta)

        # frequenza attesa con nucleotidi equiprobabili, e giunzione
        ax.axhline(0.25, color="0.75", lw=0.8, zorder=1)
        ax.axvline(0, color="black", lw=1, zorder=1)

        for base, (colore, tratto, spessore) in STILI.items():
            ax.plot(x, dati[base], color=colore, ls=tratto, lw=spessore, label=base)

        ax.set_title(titolo, loc="left", fontsize=9)
        ax.set_ylabel("frequenza", fontsize=9)
        ax.set_ylim(-0.04, 1.04)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
        ax.tick_params(labelsize=8)
        ax.spines[["top", "right"]].set_visible(False)

    posizioni = [-30, -20, -10, -1, 1, 10, 20, 30]
    assi[-1].set_xticks([accosta(p) for p in posizioni])
    etichette = assi[-1].set_xticklabels([f"{p:+d}" for p in posizioni])
    etichette[3].set_ha("right")
    etichette[4].set_ha("left")
    assi[-1].set_xlim(-31, 31)
    assi[-1].set_xlabel("posizione rispetto alla giunzione (nt)", fontsize=9)

    linee, nomi = assi[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.legend(linee, nomi, loc="lower center", ncol=4, frameon=False,
               fontsize=9, handlelength=3)

    fig.savefig(percorso_png, dpi=300)
    return fig


if __name__ == "__main__":
    figura_frequenze("results/profili_per_posizione.csv",
                     "results/figura_frequenze.png")
    print("salvata figura_frequenze.png")
