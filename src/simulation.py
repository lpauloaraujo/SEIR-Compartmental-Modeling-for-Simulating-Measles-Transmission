"""
simulation.py
=============
Definição de parâmetros, condições iniciais e execução das simulações
(os três experimentos do projeto).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from .model import ParametrosSEIR, seir_rhs

POPULACAO = 10_000
INFECTADOS_INICIAIS = 1
DIAS_SIMULACAO = 180
PONTOS_POR_DIA = 10

COBERTURAS_VACINAIS = [0.00, 0.70, 0.80, 0.90, 0.95]
VALORES_R0 = [8, 10, 12, 15, 18]
LETRAS = "ABCDE"

def condicoes_iniciais(
    populacao: float = POPULACAO,
    infectados_iniciais: float = INFECTADOS_INICIAIS,
    cobertura_vacinal: float = 0.0,
) -> list[float]:
    """
    Monta o estado inicial [S0, E0, I0, R0].

    A vacinação é idealizada: os vacinados começam já imunizados (compartimento R).
        S(0) = (1 - p) * N - I(0)
        R(0) = p * N
        E(0) = 0

    Garante S(0) + E(0) + I(0) + R(0) = N.
    """
    if not 0.0 <= cobertura_vacinal <= 1.0:
        raise ValueError("A cobertura vacinal deve estar entre 0 e 1.")

    r_inicial = cobertura_vacinal * populacao
    s_inicial = (1.0 - cobertura_vacinal) * populacao - infectados_iniciais
    if s_inicial < 0:
        raise ValueError("Infectados iniciais excedem a população não vacinada.")

    y0 = [s_inicial, 0.0, float(infectados_iniciais), r_inicial]
    assert np.isclose(sum(y0), populacao), "S+E+I+R deve ser igual a N."
    return y0

def simular(
    params: ParametrosSEIR,
    y0: list[float],
    dias: int = DIAS_SIMULACAO,
    pontos_por_dia: int = PONTOS_POR_DIA,
) -> pd.DataFrame:
    """
    Resolve o sistema SEIR com scipy.integrate.solve_ivp e devolve um DataFrame
    com as colunas: tempo, S, E, I, R.
    """
    t_eval = np.linspace(0, dias, dias * pontos_por_dia + 1)

    solucao = solve_ivp(
        fun=seir_rhs,
        t_span=(0, dias),
        y0=y0,
        t_eval=t_eval,
        args=(params.beta, params.sigma, params.gamma, params.populacao),
        method="RK45",
        rtol=1e-8,
        atol=1e-10,
    )
    if not solucao.success:
        raise RuntimeError(f"Falha na integração numérica: {solucao.message}")

    return pd.DataFrame(
        {
            "tempo": solucao.t,
            "S": solucao.y[0],
            "E": solucao.y[1],
            "I": solucao.y[2],
            "R": solucao.y[3],
        }
    )


def desvio_conservacao(df: pd.DataFrame, populacao: float) -> float:
    """Maior desvio absoluto de S+E+I+R em relação a N (deve ser ~0)."""
    total = df[["S", "E", "I", "R"]].sum(axis=1)
    return float((total - populacao).abs().max())

def calcular_metricas(
    df: pd.DataFrame, params: ParametrosSEIR, y0: list[float]
) -> dict:
    """
    Métricas de um cenário:
      - pico_infectados: maior número de infectados simultâneos
      - dia_pico: dia em que o pico ocorre
      - total_infectados: indivíduos que passaram pela doença (E0 + I0 + quem saiu de S)
      - taxa_ataque_pct: total_infectados / N
      - suscetiveis_finais: S ao fim da simulação
      - r_efetivo_inicial: R0 * S(0) / N
      - epidemia_encerrada: True se E + I < 1 ao final da simulação
    """
    s0, e0, i0, _ = y0
    idx_pico = int(df["I"].idxmax())
    s_final = float(df["S"].iloc[-1])
    total = (s0 - s_final) + e0 + i0
    ativos_final = float(df["E"].iloc[-1] + df["I"].iloc[-1])

    return {
        "pico_infectados": float(df["I"].iloc[idx_pico]),
        "dia_pico": float(df["tempo"].iloc[idx_pico]),
        "total_infectados": float(total),
        "taxa_ataque_pct": 100.0 * float(total) / params.populacao,
        "suscetiveis_finais": s_final,
        "r_efetivo_inicial": params.r0 * s0 / params.populacao,
        "epidemia_encerrada": ativos_final < 1.0,
    }

def experimento_1(
    params: ParametrosSEIR | None = None, dias: int = DIAS_SIMULACAO
) -> tuple[pd.DataFrame, dict]:
    """Experimento 1: propagação natural (sem vacinação, 1 infectado inicial)."""
    params = params or ParametrosSEIR(populacao=POPULACAO)
    y0 = condicoes_iniciais(params.populacao, INFECTADOS_INICIAIS, 0.0)
    df = simular(params, y0, dias)
    return df, calcular_metricas(df, params, y0)

def experimento_2(
    params: ParametrosSEIR | None = None,
    coberturas: list[float] = COBERTURAS_VACINAIS,
    dias: int = DIAS_SIMULACAO,
) -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    """Experimento 2: impacto da cobertura vacinal (R0 fixo)."""
    params = params or ParametrosSEIR(populacao=POPULACAO)
    series: dict[str, pd.DataFrame] = {}
    linhas = []

    for letra, p in zip(LETRAS, coberturas):
        rotulo = f"{letra} ({p:.0%})"
        y0 = condicoes_iniciais(params.populacao, INFECTADOS_INICIAIS, p)
        df = simular(params, y0, dias)
        series[rotulo] = df
        linhas.append(
            {"cenario": rotulo, "cobertura_pct": 100 * p}
            | calcular_metricas(df, params, y0)
        )

    return series, pd.DataFrame(linhas)

def experimento_3(
    params: ParametrosSEIR | None = None,
    valores_r0: list[float] = VALORES_R0,
    dias: int = DIAS_SIMULACAO,
) -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    """Experimento 3: variação da transmissibilidade (sem vacinação)."""
    base = params or ParametrosSEIR(populacao=POPULACAO)
    series: dict[str, pd.DataFrame] = {}
    linhas = []

    for letra, r0 in zip(LETRAS, valores_r0):
        p = base.com(r0=r0)
        rotulo = f"{letra} (R0={r0:g})"
        y0 = condicoes_iniciais(p.populacao, INFECTADOS_INICIAIS, 0.0)
        df = simular(p, y0, dias)
        series[rotulo] = df
        linhas.append({"cenario": rotulo, "r0": r0} | calcular_metricas(df, p, y0))

    return series, pd.DataFrame(linhas)
