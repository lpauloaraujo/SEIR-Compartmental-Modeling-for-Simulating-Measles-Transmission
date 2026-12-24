from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from src import plots
from src.model import ParametrosSEIR
from src.simulation import (
    DIAS_SIMULACAO,
    POPULACAO,
    desvio_conservacao,
    experimento_1,
    experimento_2,
    experimento_3,
)

COLUNAS_TABELA = [
    "cenario",
    "pico_infectados",
    "dia_pico",
    "total_infectados",
    "taxa_ataque_pct",
    "suscetiveis_finais",
    "r_efetivo_inicial",
    "epidemia_encerrada",
]

def empilhar(series: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Junta as séries de vários cenários em um único DataFrame (formato longo)."""
    return pd.concat(
        [df.assign(cenario=rotulo) for rotulo, df in series.items()],
        ignore_index=True,
    )

def imprimir_tabela(titulo: str, tabela: pd.DataFrame, colunas: list[str]) -> None:
    print(f"\n{titulo}")
    print("-" * len(titulo))
    print(
        tabela[colunas].to_string(
            index=False,
            float_format=lambda x: f"{x:,.1f}",
        )
    )

def main() -> None:
    parser = argparse.ArgumentParser(description="Simulação SEIR do sarampo")
    parser.add_argument("--dias", type=int, default=DIAS_SIMULACAO,
                        help="duração da simulação em dias (padrão: 180)")
    parser.add_argument("--saida", type=str, default="results",
                        help="pasta de saída (padrão: results)")
    args = parser.parse_args()

    saida = Path(__file__).parent / args.saida
    saida.mkdir(parents=True, exist_ok=True)

    params = ParametrosSEIR(populacao=POPULACAO)
    print("Parâmetros: "
          f"R0={params.r0:g}, TE={params.te:g} d, TI={params.ti:g} d, N={params.populacao:,.0f}")
    print(f"            sigma={params.sigma:.4f}/dia, gamma={params.gamma:.4f}/dia, "
          f"beta={params.beta:.4f}/dia")
    print(f"Limiar teórico de imunidade coletiva (1 - 1/R0): {1 - 1 / params.r0:.1%}")

    df1, met1 = experimento_1(params, args.dias)
    print(f"\nExperimento 1 - desvio máximo de S+E+I+R em relação a N: "
          f"{desvio_conservacao(df1, params.populacao):.2e}")
    imprimir_tabela("Experimento 1 - Propagação natural",
                    pd.DataFrame([{"cenario": "Sem vacinação"} | met1]), COLUNAS_TABELA)
    df1.to_csv(saida / "exp1_propagacao_natural.csv", index=False)
    plots.grafico_compartimentos(df1, saida / "grafico1_compartimentos.png")

    series2, met2 = experimento_2(params, dias=args.dias)
    imprimir_tabela("Experimento 2 - Impacto da vacinação",
                    met2, ["cobertura_pct"] + COLUNAS_TABELA)
    empilhar(series2).to_csv(saida / "exp2_vacinacao_series.csv", index=False)
    met2.to_csv(saida / "exp2_vacinacao_metricas.csv", index=False)
    plots.grafico_vacinacao(series2, saida / "grafico2_vacinacao.png")

    series3, met3 = experimento_3(params, dias=args.dias)
    imprimir_tabela("Experimento 3 - Variação de R0",
                    met3, ["r0"] + COLUNAS_TABELA)
    empilhar(series3).to_csv(saida / "exp3_r0_series.csv", index=False)
    met3.to_csv(saida / "exp3_r0_metricas.csv", index=False)
    plots.grafico_r0(series3, saida / "grafico3_r0.png")

    plots.grafico_picos(met2, met3, saida / "grafico4_picos.png")

    consolidada = pd.concat(
        [
            pd.DataFrame([{"experimento": "1", "cenario": "Sem vacinação"} | met1]),
            met2.assign(experimento="2"),
            met3.assign(experimento="3"),
        ],
        ignore_index=True,
    )
    consolidada.to_csv(saida / "tabela_metricas.csv", index=False)

    print(f"\nResultados salvos em: {saida}")


if __name__ == "__main__":
    main()
