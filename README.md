🦠📈 Simulação da Propagação do Sarampo
Utilizando o Modelo Compartimental SEIR

Este projeto foi desenvolvido como trabalho da disciplina de epidemiologia computacional.

O objetivo é simular a propagação do sarampo em uma população hipotética de 10.000 indivíduos por meio do modelo compartimental SEIR (Suscetíveis, Expostos, Infectados e Recuperados), analisando como a vacinação e a transmissibilidade da doença (R₀) influenciam a velocidade e a intensidade de um surto.

▶️ Instruções de Execução

Instale as dependências e inicie a simulação executando o arquivo:

pip install -r requirements.txt
python main.py

O programa roda os três experimentos, imprime as tabelas de métricas no terminal e salva gráficos e arquivos CSV na pasta results/.

Opções

--dias N: duração da simulação em dias (padrão: 180).
--saida PASTA: pasta onde os resultados são salvos (padrão: results).
python main.py --dias 720 --saida results_720

A simulação é determinística, ou seja, não depende de semente aleatória: duas execuções com os mesmos parâmetros produzem exatamente os mesmos resultados.

🧮 O Modelo

A população é dividida em quatro compartimentos, com fluxo S → E → I → R:

S (Suscetíveis): podem ser infectados.
E (Expostos): infectados em período de latência, ainda não transmitem.
I (Infectados): na fase infecciosa, transmitem a doença.
R (Recuperados): imunes (por recuperação ou, no modelo, por vacinação).
dS/dt = -β·S·I/N
dE/dt =  β·S·I/N - σ·E
dI/dt =  σ·E - γ·I
dR/dt =  γ·I
Parâmetro	Valor	Significado
R₀	12	Número básico de reprodução
T_E	11 dias	Período médio de latência (σ = 1/T_E ≈ 0,0909)
T_I	9 dias	Período médio de infecção (γ = 1/T_I ≈ 0,1111)
β	1,3333	Taxa de transmissão (β = R₀ · γ)
N	10.000	População total

Condição inicial: S(0) = 9.999, E(0) = 0, I(0) = 1, R(0) = 0, com horizonte de 180 dias.

A vacinação não entra nas equações. Os vacinados começam a simulação no compartimento R, de modo que S(0) = (1 − p)·N − I(0) e R(0) = p·N, em que p é a cobertura vacinal (vacinação idealizada, sem falhas).

O sistema é resolvido com scipy.integrate.solve_ivp (método RK45, rtol=1e-8, atol=1e-10).

🧪 Experimentos
Propagação natural: população sem imunidade prévia e um infectado inicial.
Impacto da vacinação: coberturas de 0%, 70%, 80%, 90% e 95%.
Variação da transmissibilidade: R₀ = 8, 10, 12, 15 e 18, sem vacinação.
📊 Resultados

Os arquivos gerados em results/ são:

Arquivo	Conteúdo
grafico1_compartimentos.png	Evolução de S, E, I e R (experimento 1)
grafico2_vacinacao.png	Infectados por cobertura vacinal
grafico3_r0.png	Infectados por valor de R₀
grafico4_picos.png	Pico de infectados por cenário (experimentos 2 e 3)
tabela_metricas.csv	Métricas consolidadas dos três experimentos
exp1_propagacao_natural.csv	Série temporal do experimento 1
exp2_vacinacao_series.csv, exp3_r0_series.csv	Séries temporais por cenário (coluna cenario)
exp2_vacinacao_metricas.csv, exp3_r0_metricas.csv	Métricas por cenário

Resumo do experimento 2 (R₀ = 12, 180 dias):

Cobertura	Pico de infectados	Dia do pico
0%	2.835	44,9
70%	479	95,8
80%	194	137,9
90%	2	180,0 *
95%	1	0,0 (sem surto)

* Nesse cenário o pico não é real: a epidemia é lenta e ainda está ativa no último dia simulado.

Evolução dos compartimentos

Infectados por cobertura vacinal

⚠️ Atenção ao horizonte de 180 dias

Quando o R efetivo inicial (R₀ · S(0)/N) é próximo de 1, a epidemia é lenta e pode não terminar em 180 dias. Isso aparece na coluna epidemia_encerrada = False das métricas, e nesses casos pico, dia do pico e total de infectados refletem apenas a janela simulada. Para esses cenários, execute com um horizonte maior, por exemplo python main.py --dias 720.

🗂️ Estrutura do Projeto
sarampo-seir/
├── src/
│   ├── model.py        # equações diferenciais do SEIR e parâmetros
│   ├── simulation.py   # condições iniciais, integração numérica, métricas e experimentos
│   └── plots.py        # geração dos gráficos
├── results/            # gráficos e CSVs gerados pelo main.py
├── article/            # artigo científico
├── main.py             # execução principal
├── requirements.txt
└── README.md
📄 Artigo

O artigo completo, com a fundamentação teórica, a metodologia e a discussão dos resultados, está na pasta article/.

📌 Observações Finais

Este projeto tem caráter acadêmico e foi desenvolvido com fins didáticos, servindo como uma aplicação prática da modelagem compartimental na epidemiologia computacional.

O modelo é determinístico e assume mistura homogênea da população, vacinação perfeita e população fechada (sem nascimentos, mortes ou migração). Não há estrutura etária ou geográfica, nem calibração com dados reais. Os parâmetros são valores de referência da literatura, e os resultados devem ser lidos de forma qualitativa.
