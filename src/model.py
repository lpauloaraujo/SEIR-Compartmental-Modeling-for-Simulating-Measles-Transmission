from __future__ import annotations

from dataclasses import dataclass, replace


@dataclass(frozen=True)
class ParametrosSEIR:
    """Parâmetros epidemiológicos do modelo (valores de referência para o sarampo)."""

    r0: float = 12.0          # número básico de reprodução
    te: float = 11.0          # período médio de latência (dias)
    ti: float = 9.0           # período médio de infecção (dias)
    populacao: float = 10_000  # população total N

    def __post_init__(self) -> None:
        for nome in ("r0", "te", "ti", "populacao"):
            if getattr(self, nome) <= 0:
                raise ValueError(f"O parâmetro '{nome}' deve ser positivo.")

    @property
    def sigma(self) -> float:
        """Taxa de progressão de exposto para infectado (1/dia)."""
        return 1.0 / self.te

    @property
    def gamma(self) -> float:
        """Taxa de recuperação (1/dia)."""
        return 1.0 / self.ti

    @property
    def beta(self) -> float:
        """Taxa de transmissão (1/dia): beta = R0 * gamma."""
        return self.r0 * self.gamma

    def com(self, **alteracoes) -> "ParametrosSEIR":
        """Retorna uma cópia dos parâmetros com os campos alterados."""
        return replace(self, **alteracoes)


def seir_rhs(t, y, beta: float, sigma: float, gamma: float, N: float):

    S, E, I, R = y

    novas_exposicoes = beta * S * I / N

    dS = -novas_exposicoes
    dE = novas_exposicoes - sigma * E
    dI = sigma * E - gamma * I
    dR = gamma * I

    return [dS, dE, dI, dR]
