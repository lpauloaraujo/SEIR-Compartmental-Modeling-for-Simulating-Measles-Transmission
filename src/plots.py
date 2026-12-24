"""
plots.py
========
Geração dos gráficos dos experimentos (salvos como PNG).
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg") 
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

COR_S = "#0072B2"
COR_E = "#E69F00"
COR_I = "#D55E00"
COR_R = "#009E73"

plt.rcParams.update(
    {
        "figure.dpi": 100,
        "savefig.dpi": 200,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "font.size": 11,
    }
)


def _salvar(fig: plt.Figure, caminho: Path) -> Path:
    caminho.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(caminho, bbox_inches="tight")
    plt.close(fig)
    return caminho


def _cores_sequenciais(n: int):
    return plt.cm.viridis(np.linspace(0.05, 0.9, n))

def grafico_compartimentos(df: pd.DataFrame, caminho: Path) -> Path:
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(df["tempo"], df["S"], color=COR_S, lw=2, label="Suscetíveis (S)")
    ax.plot(df["tempo"], df["E"], color=COR_E, lw=2, label="Expostos (E)")
    ax.plot(df["tempo"], df["I"], color=COR_I, lw=2, label="Infectados (I)")
    ax.plot(df["tempo"], df["R"], color=COR_R, lw=2, label="Recuperados (R)")

    ax.set_xlabel("Tempo (dias)")
    ax.set_ylabel("Número de indivíduos")
    ax.set_title("Experimento 1 - Evolução dos compartimentos (sem vacinação)")
    ax.legend(frameon=False)
    return _salvar(fig, caminho)

def grafico_vacinacao(series: dict[str, pd.DataFrame], caminho: Path) -> Path:
    fig, ax = plt.subplots(figsize=(9, 5.5))
    cores = _cores_sequenciais(len(series))

    for cor, (rotulo, df) in zip(cores, series.items()):
        ax.plot(df["tempo"], df["I"], color=cor, lw=2, label=rotulo)

    ax.set_xlabel("Tempo (dias)")
    ax.set_ylabel("Infectados (I)")
    ax.set_title("Experimento 2 - Infectados por cobertura vacinal")
    ax.legend(title="Cenário (cobertura)", frameon=False)
    return _salvar(fig, caminho)

def grafico_r0(series: dict[str, pd.DataFrame], caminho: Path) -> Path:
    fig, ax = plt.subplots(figsize=(9, 5.5))
    cores = _cores_sequenciais(len(series))

    for cor, (rotulo, df) in zip(cores, series.items()):
        ax.plot(df["tempo"], df["I"], color=cor, lw=2, label=rotulo)

    ax.set_xlabel("Tempo (dias)")
    ax.set_ylabel("Infectados (I)")
    ax.set_title("Experimento 3 - Infectados por valor de $R_0$")
    ax.legend(title="Cenário", frameon=False)
    return _salvar(fig, caminho)

def grafico_picos(
    metricas_vacinacao: pd.DataFrame, metricas_r0: pd.DataFrame, caminho: Path
) -> Path:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), sharey=True)

    for ax, tabela, titulo in (
        (ax1, metricas_vacinacao, "Experimento 2 - Cobertura vacinal"),
        (ax2, metricas_r0, "Experimento 3 - Valor de $R_0$"),
    ):
        cores = _cores_sequenciais(len(tabela))
        barras = ax.bar(tabela["cenario"], tabela["pico_infectados"], color=cores)
        ax.bar_label(barras, fmt="%.0f", padding=3)
        ax.set_title(titulo)
        ax.set_xlabel("Cenário")
        ax.tick_params(axis="x", rotation=20)
        ax.grid(axis="x", visible=False)
        ax.margins(y=0.12)

    ax1.set_ylabel("Pico de infectados simultâneos")
    return _salvar(fig, caminho)
