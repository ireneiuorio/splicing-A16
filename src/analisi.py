"""
Assignment A16 - Informazione posizionale nello splicing
Irene Iuorio, matricola NF22500381, gruppo BioBit

Domanda: l'informazione discriminante si concentra intorno alla giunzione?

Uso:       python src/analisi.py > results/output_completo.txt
Ingresso:  data/splice.data   (UCI, DOI 10.24432/C5M888)
Uscite:    profili_per_posizione.csv, risultati_finestre.csv,
           risultati_fold_casuali.csv, figura1_profili.png, figura2_finestre.png
"""

import collections
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")            # salva le figure senza aprire finestre
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import ttest_rel
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import GridSearchCV, StratifiedGroupKFold, StratifiedKFold

# avviso innocuo di matplotlib sulla spaziatura dei pannelli della figura 1
warnings.filterwarnings("ignore", message="This figure includes Axes")

# --- lettura del file: classe, nome, sequenza ---
PATH = Path("data/splice.data")

righe = []
for linea in PATH.read_text().splitlines():
    linea = linea.strip()
    if not linea:
        continue
    pezzi = [p.strip() for p in linea.split(",")]
    righe.append({
        "classe": pezzi[0],
        "nome":   pezzi[1],
        "seq":    "".join(pezzi[2:]),
    })

df = pd.DataFrame(righe)

print("\n" + "="*50)
print("DIAGNOSI")
print("="*50)

# --- 1. sequenze duplicate ---
dup = df.seq.duplicated(keep=False)
print("\nrighe coinvolte in duplicati:", dup.sum())
print("sequenze distinte che si ripetono:", df.loc[dup, "seq"].nunique())

# --- 2. duplicati con etichette DISCORDI ---
etichette = df.groupby("seq").classe.nunique()
discordi = etichette[etichette > 1].index
print("\nsequenze con etichette discordi:", len(discordi))
for s in discordi:
    print(df[df.seq == s][["nome", "classe"]].to_string(index=False))

# --- 3. alfabeto ---
simboli = collections.Counter("".join(df.seq))
print("\nsimboli presenti:", dict(simboli))
ambigue = ~df.seq.str.fullmatch("[ACGT]{60}")
print("sequenze con simboli ambigui:", ambigue.sum())
print("di che classe:", df.loc[ambigue, "classe"].value_counts().to_dict())

print("righe:", len(df))
print(df.classe.value_counts())
print("lunghezze trovate:", set(df.seq.str.len()))
print("\nprima riga:")
print(df.iloc[0].to_dict())

conteggi = df.seq.value_counts()
piu_ripetuta = conteggi.index[0]
print("\nla sequenza più ripetuta compare", conteggi.iloc[0], "volte:")
print(df[df.seq == piu_ripetuta][["nome", "classe"]].to_string(index=False))

print("\n" + "="*50)
print("PULIZIA")
print("="*50)

# 1. via la sequenza con etichette discordi (entrambe le righe)
pulito = df[~df.seq.isin(discordi)]

# 2. dei duplicati tengo una copia sola
pulito = pulito.drop_duplicates(subset="seq", keep="first").reset_index(drop=True)

print("\nprima: ", len(df), "righe")
print("dopo:  ", len(pulito), "righe")
print("rimosse:", len(df) - len(pulito))
print("\nper classe dopo la pulizia:")
print(pulito.classe.value_counts())

# quanto ha perso ogni classe
print("\nperdita per classe:")
for c in ["EI", "IE", "N"]:
    a, b = (df.classe == c).sum(), (pulito.classe == c).sum()
    print(f"  {c}: {a} -> {b}  ({a-b} rimosse, {(a-b)/a:.1%})")

print("\n" + "="*50)
print("CODIFICA")
print("="*50)

BASI = ["A", "C", "G", "T"]
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

# tabella: per ogni simbolo, 4 numeri che sommano a 1
tabella = np.zeros((128, 4))
for simbolo, compatibili in IUPAC.items():
    for b in compatibili:
        tabella[ord(simbolo), BASI.index(b)] = 1.0 / len(compatibili)

codici = np.frombuffer("".join(pulito.seq).encode("ascii"), dtype=np.uint8)
codici = codici.reshape(len(pulito), 60)
X = tabella[codici]
y = pulito.classe.to_numpy()

# la voce GenBank (entry) da cui viene ogni sequenza: serve per la validazione
pulito["voce"] = pulito.nome.str.replace(r"-(DONOR|ACCEPTOR|NEG)-\d+$", "", regex=True)
gruppi = pulito.voce.to_numpy()

print("\nforma della matrice X:", X.shape)
print("ogni posizione somma a 1?", np.allclose(X.sum(axis=2), 1.0))
print("voci GenBank distinte:", pulito.voce.nunique())

print("\nprima sequenza, intorno alla giunzione:")
for i in [28, 29, 30, 31]:
    pos = i - 30 if i < 30 else i - 29
    print(f"  pos {pos:+d}  lettera {pulito.seq.iloc[0][i]}  ->  {X[0, i]}")

print("\n" + "="*50)
print("LATO A - ENTROPIA PER POSIZIONE")
print("="*50)

CLASSI = ["EI", "IE", "N"]
posizioni = np.array([i - 30 for i in range(30)] + [i - 29 for i in range(30, 60)])

frequenze = {}
info = {}
for c in CLASSI:
    P = X[y == c].mean(axis=0)
    frequenze[c] = P
    with np.errstate(divide="ignore", invalid="ignore"):
        H = -np.where(P > 0, P * np.log2(P), 0.0).sum(axis=1)
    info[c] = 2.0 - H

for c in CLASSI:
    R = info[c]
    print(f"\n{c}   (n = {np.sum(y == c)})")
    print(f"  informazione totale sulle 60 posizioni: {R.sum():.2f} bit")
    print("  le 5 posizioni piu' informative:")
    for i in np.argsort(R)[::-1][:5]:
        p = frequenze[c][i]
        dominante = BASI[int(np.argmax(p))]
        print(f"    pos {posizioni[i]:+3d}:  {R[i]:.2f} bit   dominante {dominante} ({p.max():.1%})")

# frequenze, entropia e informazione per posizione, una riga per classe e posizione
profili = pd.concat([
    pd.DataFrame({"classe": c, "posizione": posizioni,
                  **{b: frequenze[c][:, j] for j, b in enumerate(BASI)},
                  "entropia": 2.0 - info[c], "informazione": info[c]})
    for c in CLASSI])
profili.round(4).to_csv("results/profili_per_posizione.csv", index=False)

# quanta informazione apparente ci si aspetta solo perche' il campione e' finito
print("\neffetto atteso del campione finito, sulle 60 posizioni:")
for c in CLASSI:
    print(f"  {c}: {60 * 3 / (2 * np.log(2) * np.sum(y == c)):.2f} bit")

print("\n" + "="*50)
print("LATO A - ASIMMETRIA EI / IE")
print("="*50)

print("\nlarghezza della finestra che cattura il 90% dell'informazione:")
for c in ["EI", "IE"]:
    R = info[c]
    for mezza in range(1, 31):
        if R[30-mezza:30+mezza].sum() / R.sum() >= 0.90:
            print(f"  {c}: {2*mezza} nt   (su {R.sum():.2f} bit totali)")
            break

print("\nfrequenza di C o T nelle posizioni da -30 a -6:")
for c in CLASSI:
    P = frequenze[c]
    print(f"  {c}: {(P[:, 1] + P[:, 3])[0:25].mean():.3f}")
print("  atteso per puro caso: 0.500")

print("\nquota dell'informazione catturata da ogni finestra:")
print("  finestra      EI       IE")
for w in [10, 20, 40, 60]:
    q = {c: info[c][30-w//2:30+w//2].sum() / info[c].sum() for c in ["EI", "IE"]}
    print(f"   {w:2d} nt      {q['EI']:6.1%}   {q['IE']:6.1%}") 

print("\n" + "="*50)
print("LATO B - CLASSIFICAZIONE PER FINESTRA")
print("="*50)

SEED = 0
FINESTRE = [10, 20, 40, 60]

# gli STESSI 5 fold per tutte le finestre, raggruppati per voce GenBank
cv_esterna = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
fold = list(cv_esterna.split(X[:, 0, :], y, groups=gruppi))
cv_interna = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=SEED)

print("\nverifica che addestramento e test non si tocchino:")
seq_arr = pulito.seq.to_numpy()
for k, (tr, te) in enumerate(fold):
    cs = len(set(seq_arr[tr]) & set(seq_arr[te]))
    cg = len(set(gruppi[tr]) & set(gruppi[te]))
    print(f"  fold {k}: {len(tr)} addestramento / {len(te)} test | sequenze in comune {cs} | voci in comune {cg}")

print("\naddestramento (circa un minuto)...")
risultati = []
for w in FINESTRE:
    a, b = 30 - w // 2, 30 + w // 2
    Xw = X[:, a:b, :].reshape(len(X), -1)
    for k, (tr, te) in enumerate(fold):
        ricerca = GridSearchCV(
            LogisticRegression(max_iter=3000),
            {"C": [0.01, 0.1, 1.0, 10.0, 100.0]},
            cv=cv_interna, scoring="f1_macro", n_jobs=-1,
        )
        ricerca.fit(Xw[tr], y[tr], groups=gruppi[tr])
        pred = ricerca.best_estimator_.predict(Xw[te])
        per_classe = f1_score(y[te], pred, labels=CLASSI, average=None)
        risultati.append({
            "finestra": w, "fold": k,
            "f1_macro": f1_score(y[te], pred, average="macro"),
            "f1_EI": per_classe[0], "f1_IE": per_classe[1], "f1_N": per_classe[2],
            "C": ricerca.best_params_["C"],
        })
    m = np.mean([r["f1_macro"] for r in risultati if r["finestra"] == w])
    print(f"  finestra {w:2d} nt  ->  F1 macro {m:.4f}")

res = pd.DataFrame(risultati)
res.to_csv("results/risultati_finestre.csv", index=False)
print("\nriepilogo (media sui 5 fold):")
print(res.groupby("finestra")[["f1_macro", "f1_EI", "f1_IE", "f1_N"]].mean().round(4).to_string())

print("\n" + "="*50)
print("CONTROLLO 1 - BASELINE A REGOLA FISSA")
print("="*50)

seqs = pulito.seq.to_numpy()
ha_gt = np.array([s[30:32] == "GT" for s in seqs])
ha_ag = np.array([s[28:30] == "AG" for s in seqs])

print("\nquante sequenze hanno i motivi:")
print(f"  GT in +1,+2: {ha_gt.sum()}")
print(f"  AG in -2,-1: {ha_ag.sum()}")
print(f"  tutti e due: {(ha_gt & ha_ag).sum()}")

def regola(prima_gt=True):
    p = np.full(len(seqs), "N", dtype=object)
    if prima_gt:
        p[ha_ag] = "IE"
        p[ha_gt] = "EI"
    else:
        p[ha_gt] = "EI"
        p[ha_ag] = "IE"
    return p

print("\nvoti, valutati sugli stessi fold del modello:")
for nome, prima in [("regola GT/AG, prima guardo GT", True),
                    ("regola GT/AG, prima guardo AG", False)]:
    pred = regola(prima)
    voti = [f1_score(y[te], pred[te], average="macro") for _, te in fold]
    print(f"  {nome}: {np.mean(voti):.4f}")

sempre_n = np.full(len(seqs), "N", dtype=object)
voti = [f1_score(y[te], sempre_n[te], average="macro") for _, te in fold]
print(f"  sempre la classe maggioritaria N:  {np.mean(voti):.4f}")
print(f"  modello, finestra di 40 nt:        {res[res.finestra==40].f1_macro.mean():.4f}")

print("\n" + "="*50)
print("DA DOVE VENGONO GLI AG DI TROPPO?")
print("="*50)

motivo = np.where(ha_gt & ha_ag, "tutti e due",
         np.where(ha_gt, "solo GT",
         np.where(ha_ag, "solo AG", "nessuno")))
print()
print(pd.crosstab(y, motivo).to_string())

print("\npercentuale di ogni classe che ha AG in -2,-1:")
for c in CLASSI:
    print(f"  {c}: {ha_ag[y == c].mean():6.1%}")
print("  atteso per puro caso:  6.2%")

print("\nle ultime tre lettere dell'esone nelle EI:")
seqEI = seqs[y == "EI"]
for idx, pos in [(27, "-3"), (28, "-2"), (29, "-1")]:
    conta = pd.Series([s[idx] for s in seqEI]).value_counts(normalize=True)
    print(f"  pos {pos}: " + ",  ".join(f"{b} {v:.0%}" for b, v in conta.head(2).items()))

print("\n" + "="*50)
print("CONTROLLO 2 - PERMUTAZIONE DELLE ETICHETTE")
print("="*50)

C_scelta = res[res.finestra == 40].C.mode().iloc[0]
Xw = X[:, 10:50, :].reshape(len(X), -1)
reale = res[res.finestra == 40].f1_macro.mean()
print(f"\nuso C = {C_scelta}, la piu' scelta dal modello vero a 40 nt")
print("100 permutazioni, ci vogliono alcuni minuti...")

rng = np.random.default_rng(SEED)
permutati = []
for i in range(100):
    y_mescolato = rng.permutation(y)
    voti = []
    for tr, te in fold:
        m = LogisticRegression(max_iter=3000, C=C_scelta).fit(Xw[tr], y_mescolato[tr])
        voti.append(f1_score(y_mescolato[te], m.predict(Xw[te]), average="macro"))
    permutati.append(np.mean(voti))
    if (i + 1) % 25 == 0:
        print(f"  {i+1}/100")

permutati = np.array(permutati)
p = (np.sum(permutati >= reale) + 1) / (len(permutati) + 1)

print(f"\nF1 macro con etichette mescolate:  {permutati.mean():.4f} +/- {permutati.std():.4f}")
print(f"la migliore delle 100 permutazioni: {permutati.max():.4f}")
print(f"F1 macro VERA:                      {reale:.4f}")
print(f"\np empirico = {p:.3f}")

print("\n" + "="*50)
print("CONTROLLO 3 - FOLD CASUALI")
print("="*50)

cv_casuale = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
fold_casuale = list(cv_casuale.split(X[:, 0, :], y))
cv_int_casuale = StratifiedKFold(n_splits=3, shuffle=True, random_state=SEED)

print("\ncon fold casuali, quante voci stanno sia in addestramento che in test:")
for k, (tr, te) in enumerate(fold_casuale):
    print(f"  fold {k}: voci in comune {len(set(gruppi[tr]) & set(gruppi[te]))}")

print("\naddestramento con fold casuali, circa un minuto...")
ris_casuale = []
for w in FINESTRE:
    a, b = 30 - w // 2, 30 + w // 2
    Xw2 = X[:, a:b, :].reshape(len(X), -1)
    for k, (tr, te) in enumerate(fold_casuale):
        ric = GridSearchCV(
            LogisticRegression(max_iter=3000),
            {"C": [0.01, 0.1, 1.0, 10.0, 100.0]},
            cv=cv_int_casuale, scoring="f1_macro", n_jobs=-1,
        )
        ric.fit(Xw2[tr], y[tr])
        pred = ric.best_estimator_.predict(Xw2[te])
        ris_casuale.append({"finestra": w, "fold": k,
                            "f1_macro": f1_score(y[te], pred, average="macro")})
    m = np.mean([r["f1_macro"] for r in ris_casuale if r["finestra"] == w])
    print(f"  finestra {w:2d} nt  ->  F1 macro {m:.4f}")

rc = pd.DataFrame(ris_casuale)
rc.to_csv("results/risultati_fold_casuali.csv", index=False)

print("\nconfronto fra i due schemi:")
print("  finestra   per voce   casuali   differenza")
for w in FINESTRE:
    a = res[res.finestra == w].f1_macro.mean()
    b = rc[rc.finestra == w].f1_macro.mean()
    print(f"   {w:2d} nt      {a:.4f}     {b:.4f}     {a-b:+.4f}")

print("\n" + "="*50)
print("FIGURE")
print("="*50)

ROSA   = {"EI": "#AD1457", "IE": "#EC407A", "N": "#9E9E9E"}
MARK   = {"EI": "o", "IE": "s", "N": None}
LINEA  = {"EI": "-", "IE": "-", "N": (0, (4, 2))}
ETICH  = {"EI": "EI (donatore)", "IE": "IE (accettore)", "N": "N (non-sito)"}

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 400, "savefig.bbox": "tight",
})

xi = np.arange(60)
TICK_I = [0, 10, 20, 39, 49, 59]
TICK_L = ["-30", "-20", "-10", "+10", "+20", "+30"]

# figura 1: profili per posizione

fig, axs = plt.subplots(3, 1, figsize=(7.2, 4.7),
                        gridspec_kw={"height_ratios": [1.0, 1.0, 1.5], "hspace": 0.38})

for ax, c in zip(axs[:2], ["EI", "IE"]):
    ax.bar(xi, info[c], width=0.85, color=ROSA[c], linewidth=0, zorder=3)
    ax.plot(xi, info["N"], color=ROSA["N"], ls=(0, (4, 2)), lw=1.1, zorder=2)
    ax.axvline(29.5, color="black", lw=0.8, zorder=1)
    ax.set_ylim(0, 2.15)
    ax.set_yticks([0, 1, 2])
    ax.set_xlim(-1, 60)
    ax.set_xticks(TICK_I)
    ax.set_xticklabels([])
    ax.set_ylabel("$R$ (bit)")
    ax.text(0.012, 0.93, f"{ETICH[c]}  -  {info[c].sum():.1f} bit",
            transform=ax.transAxes, fontsize=8, color=ROSA[c], va="top")

axs[0].set_title("Il segnale sta sul confine", loc="left")
axs[0].text(0.012, 0.58, "tratteggio grigio: le N, 0.1 bit in tutto",
            transform=axs[0].transAxes, fontsize=6.5, color="#757575", va="top")

ax = axs[2]
ax.axvspan(27.5, 31.5, color="#E0E0E0", zorder=0, lw=0)
for c in CLASSI:
    P = frequenze[c]
    ax.plot(xi, P[:, 1] + P[:, 3], color=ROSA[c], ls=LINEA[c], lw=1.3,
            marker=MARK[c], ms=2.4, markevery=3, zorder=3 if c != "N" else 2)
ax.axvline(29.5, color="black", lw=0.8, zorder=1)
ax.annotate("tratto polipirimidinico (solo IE)", (14, 0.73), (0.5, 0.97),
            fontsize=7.5, color=ROSA["IE"],
            arrowprops=dict(arrowstyle="-", color=ROSA["IE"], lw=0.7))
ax.text(33, 1.09, "motivo invariante", fontsize=6.5, color="#757575", va="top")
ax.set_xlim(-1, 60)
ax.set_ylim(0, 1.15)
ax.set_xticks(TICK_I)
ax.set_xticklabels(TICK_L)
ax.set_xlabel("posizione rispetto alla giunzione (nt)")
ax.set_ylabel("frequenza di C o T")
ax.set_title("Perché IE è asimmetrica", loc="left")

for ax, lett in zip(axs, "abc"):
    ax.text(-0.075, 1.10, lett, transform=ax.transAxes,
            fontsize=10, fontweight="bold")

maniglie = [plt.Line2D([], [], color=ROSA[c], ls=LINEA[c], lw=1.3,
                       marker=MARK[c], ms=3.2,
                       label=f"{ETICH[c]}, n={int((y == c).sum())}")
            for c in CLASSI]
fig.legend(handles=maniglie, loc="lower center", ncol=3, frameon=False,
           bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig("results/figura1_profili.png")
plt.close(fig)
print("salvata figura1_profili.png")

# figura 2: prestazione per finestra
g_voce = res.groupby("finestra").f1_macro.agg(["mean", "std"])
g_cas  = rc.groupby("finestra").f1_macro.agg(["mean", "std"])

fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2))

ax = axs[0]
ax.errorbar(g_voce.index, g_voce["mean"], yerr=g_voce["std"], color=ROSA["EI"],
            ls="-", lw=1.4, marker="o", ms=5, capsize=3, elinewidth=1)
ax.errorbar(g_cas.index, g_cas["mean"], yerr=g_cas["std"], color="#9E9E9E",
            ls=(0, (4, 2)), lw=1.4, marker="^", ms=5, mfc="white",
            capsize=3, elinewidth=1)
ax.text(62, g_voce["mean"].iloc[-1] + 0.0022, "fold per voce",
        color=ROSA["EI"], fontsize=8, va="center")
ax.text(62, g_cas["mean"].iloc[-1] - 0.0024, "fold casuali",
        color="#757575", fontsize=8, va="center")
ax.annotate("con 1/6 della sequenza\nsi perde meno di 1 punto", (10, 0.9425), (17, 0.9315),
            fontsize=7.5, color="#757575",
            arrowprops=dict(arrowstyle="-", color="#757575", lw=0.6))
ax.set_xticks(FINESTRE)
ax.set_xlim(2, 80)
ax.set_ylim(0.926, 0.964)
ax.set_xlabel("ampiezza della finestra (nt)")
ax.set_ylabel("F1 macro")
ax.set_title("Dieci nucleotidi bastano quasi", loc="left")

ax = axs[1]
for c in CLASSI:
    s = res.groupby("finestra")[f"f1_{c}"].agg(["mean", "std"])
    ax.errorbar(s.index, s["mean"], yerr=s["std"], color=ROSA[c], ls=LINEA[c],
                lw=1.4, marker=MARK[c] or "D", ms=4.5, capsize=3, elinewidth=1)
    ax.text(62, s["mean"].iloc[-1], c, color=ROSA[c], fontsize=8.5, va="center")
ax.annotate("IE guadagna di più\nad allargare", (40, 0.9359), (24, 0.902),
            fontsize=7.5, color=ROSA["IE"],
            arrowprops=dict(arrowstyle="-", color=ROSA["IE"], lw=0.6))
ax.set_xticks(FINESTRE)
ax.set_xlim(2, 80)
ax.set_ylim(0.888, 0.993)
ax.set_xlabel("ampiezza della finestra (nt)")
ax.set_ylabel("F1 della classe")
ax.set_title("Il guadagno è soprattutto dell'accettore", loc="left")

for ax, lett in zip(axs, "ab"):
    ax.text(-0.17, 1.06, lett, transform=ax.transAxes,
            fontsize=10, fontweight="bold")

fig.tight_layout(w_pad=2.5)
fig.savefig("results/figura2_finestre.png")
plt.close(fig)
print("salvata figura2_finestre.png")

print("\n" + "="*50)
print("NUMERI PER LA RELAZIONE")
print("="*50)

print("\nF1 macro, media e dev. standard sui 5 fold (fold per voce):")
print(res.groupby("finestra").f1_macro.agg(["mean", "std"]).round(4).to_string())

print("\nF1 macro, fold casuali:")
print(rc.groupby("finestra").f1_macro.agg(["mean", "std"]).round(4).to_string())

print("\nF1 per classe, media e dev. standard:")
for c in CLASSI:
    print(f"  --- {c} ---")
    print(res.groupby("finestra")[f"f1_{c}"].agg(["mean", "std"]).round(4).to_string())

print("\nconfronti appaiati sugli stessi fold, riferimento 40 nt:")
tab = res.pivot(index="fold", columns="finestra", values="f1_macro")
for w in [10, 20, 60]:
    d = tab[w] - tab[40]
    t, p = ttest_rel(tab[w], tab[40])
    print(f"  {w:2d} nt vs 40 nt:  differenza {d.mean():+.4f}   t = {t:+.2f}   p = {p:.3f}")

print("\nvalori di C scelti dalla ricerca interna:")
print(res.groupby("finestra").C.apply(lambda s: sorted(s.tolist())).to_string())

print("\n" + "="*50)
print("VERIFICHE FINALI")
print("="*50)

print("\nguadagno da 10 a 40 nt, classe per classe, sugli stessi fold:")
guadagno = {}
for c in CLASSI:
    f10 = res[res.finestra == 10].sort_values("fold")[f"f1_{c}"].to_numpy()
    f40 = res[res.finestra == 40].sort_values("fold")[f"f1_{c}"].to_numpy()
    guadagno[c] = f40 - f10
    t, p = ttest_rel(f40, f10)
    print(f"  {c}: {guadagno[c].mean():+.4f}   migliora in {(f40 > f10).sum()} fold su 5   t = {t:.2f}   p = {p:.3f}")
t, p = ttest_rel(guadagno["IE"], guadagno["EI"])
print(f"  IE contro EI: {(guadagno['IE'] - guadagno['EI']).mean():+.4f}   t = {t:.2f}   p = {p:.3f}")

print("\nsequenze di test con una quasi copia nel training (al massimo 6 lettere diverse su 60):")
lettere = np.array([list(s) for s in pulito.seq])
quasi = 0
for tr, te in fold:
    for i in te:
        if (lettere[tr] != lettere[i]).sum(axis=1).min() <= 6:
            quasi += 1
print(f"  {quasi} su {len(pulito)}  ({quasi / len(pulito):.1%})")



voci_giunzione = set(gruppi[y != "N"])
n_con_giunzione = sum(v in voci_giunzione for v in gruppi[y == "N"])
print("\nsequenze N da voci GenBank che contengono anche una giunzione:")
print(f"  {n_con_giunzione} su {(y == 'N').sum()}")