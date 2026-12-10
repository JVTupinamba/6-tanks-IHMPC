"""
Arquivo unico de configuracao do projeto IHMPC nos 6 tanques esfericos (LIC/EQ/UFRJ) — v5 (Planta Real).

Regra KISS (Keep It Simple):
    Este e o UNICO arquivo que voce precisa editar no laboratorio.
    Toda a logica de comunicacao OPC DA, estimacao, controle e graficos le as constantes daqui.

Decisoes de projeto desta versao (v5):
    1. Amostragem direta de segundo em segundo (`TS = 1.0` s):
       - Sem rajada de leituras, sem atraso pos-escrita e sem filtro anti-vibracao.
       - A cada 1.0 s o sistema faz 1 leitura dos sensores via OPC DA, atualiza o EKF,
         calcula o IHMPC e escreve os comandos nas 4 bombas.
    2. EKF + IHMPC ativos diretamente desde `t = 0.0` s (SEM tempo de aquecimento):
       - O controlador em malha fechada e o estimador EKF ja partem operando no primeiro
         segundo (`t = 0.0` s), sem etapa previa em malha aberta.
    3. Escolha livre do par de tanques controlados em `TANQUES_CONTROLADOS`:
       - Basta mudar `TANQUES_CONTROLADOS` (ex.: `["TK3", "TK4"]`, `["TK5", "TK6"]`, `["TK1", "TK2"]`).
       - Matriz de saida C, sensores do EKF, integradores de offset, logs e graficos
         se adaptam automaticamente.
       - Pares singulares em regime permanente (`["TK3", "TK5"]` e `["TK4", "TK6"]`) sao bloqueados.
    4. SEM protecao de transbordamento e SEM parada automatica:
       - Nenhuma trava de seguranca desliga as bombas ou encerra o experimento.
       - O aviso de nivel alto (`H_AVISO_ALTO`) gera APENAS um `print` no terminal.
       - O sistema so para ao terminar `T_FINAL` ou quando o operador apertar `Ctrl+C`.
    5. Bombas boas e bombas quase sem vazao mesmo em 100%:
       - Os limites das bombas virtuais (q1_max, q2_max) sao calculados AUTOMATICAMENTE
         a partir da vazao maxima real de cada bomba fisica cadastrada em `CAL_BOMBA`.
    6. SEM vazamentos e SEM identificacao experimental de `K_VALV`:
       - Mantemos `K_VALV = 33.1` fixo do TCC.
       - O EKF usa dois integradores de offset (`d<A>`, `d<B>` em cm^3/s) apenas como acao
         integral (termo I) para garantir erro estacionario ZERO nos tanques controlados.

Unidades internas do modelo:
    - Niveis h: cm
    - Vazoes q: cm^3/s
    - Coeficientes nominais de valvula k: cm^2.5/s  (Q = k * sqrt(h))
    - Tempo t: s
"""
import numpy as np

# =============================================================================================
# 1. AMOSTRAGEM (1 s) E TANQUES CONTROLADOS
# =============================================================================================
TS = 1.0                    # Periodo de amostragem do controlador [s] (1 leitura por segundo)

# Par de tanques controlados pelo IHMPC (use exatamente 2 nomes entre "TK1".."TK6").
# Exemplos validos:
#   ["TK3", "TK4"] -> meio (padrao do TCC)
#   ["TK5", "TK6"] -> base (dinamica mais lenta; considere M_HORIZONTE = 45)
#   ["TK1", "TK2"] -> topo (niveis maximos menores; cheque `ferramentas.py checar_bombas`)
# Pares impossiveis em regime permanente (singulares): ["TK3", "TK5"] e ["TK4", "TK6"].
TANQUES_CONTROLADOS = ["TK5", "TK6"]

# =============================================================================================
# 2. CONEXAO OPC DA (OpenOPC / Intellution iFIX no Windows Server 2012 R2, Python 3.8)
# =============================================================================================
OPC_HOST = "192.168.164.107"            # IP da maquina do iFIX (deixe "" se usar "IP::Servidor" abaixo)
OPC_SERVER = "Intellution.OPCiFIX.1"    # Nome do servidor OPC DA (python ferramentas.py listar_opc --servidores)
OPC_TIMEOUT = 4.0                       # Tempo limite [s]

PREFIXO = "EQ_IFIX"               # No raiz da arvore de tags no iFIX

# Tags de LEITURA dos 6 transmissores de pressao/nivel (PT)
# Convencao do modelo: TK1, TK2 = topo | TK3, TK4 = meio | TK5, TK6 = base
TAGS_NIVEL = {
    "TK1": f"{PREFIXO}.PT-1001.F_CV",
    "TK2": f"{PREFIXO}.PT-2001.F_CV",
    "TK3": f"{PREFIXO}.PT-1002.F_CV",
    "TK4": f"{PREFIXO}.PT-2002.F_CV",
    "TK5": f"{PREFIXO}.PT-1003.F_CV",
    "TK6": f"{PREFIXO}.PT-2003.F_CV",
}

# Tags de LEITURA dos 4 medidores de vazao (FT) - usados para levantar CAL_BOMBA, log e plot de alpha
TAGS_VAZAO = {
    "P1": f"{PREFIXO}.FT-1001.F_CV",    # bomba fisica que alimenta TK1 (parcela alpha1 de q1)
    "P2": f"{PREFIXO}.FT-2001.F_CV",    # bomba fisica que alimenta TK2 (parcela alpha2 de q2)
    "PA": f"{PREFIXO}.FT-1002.F_CV",    # bomba fisica que alimenta TK4 (parcela 1-alpha1 de q1)
    "PB": f"{PREFIXO}.FT-2002.F_CV",    # bomba fisica que alimenta TK3 (parcela 1-alpha2 de q2)
}

# Tags de ESCRITA do comando [%] das 4 bombas fisicas (BB)
TAGS_BOMBA = {
    "P1": f"{PREFIXO}.BB-1001AO.F_CV",
    "P2": f"{PREFIXO}.BB-2001AO.F_CV",
    "PA": f"{PREFIXO}.BB-1002AO.F_CV",
    "PB": f"{PREFIXO}.BB-2002AO.F_CV",
}

# =============================================================================================
# 3. CALIBRACOES  >>> EDITAR COM OS RESULTADOS DO LABORATORIO <<<
# =============================================================================================
# Nivel: converte sinal bruto do PT em centimetros reais pela reta  h [cm] = a * bruto + b.
# Calibre os dois tanques escolhidos em `TANQUES_CONTROLADOS` (60 s = 60 leituras de 1 s por ponto):
#     python ferramentas.py cal_nivel TK3 60
#     python ferramentas.py cal_nivel TK4 60
# Os demais tanques ficam em (1.0, 0.0) quando nao entram no EKF.
CAL_NIVEL = {
    "TK1": (1.0, 0.0),
    "TK2": (1.0, 0.0),
    "TK3": (1.0, 0.0),      # >>> PREENCHER com: python ferramentas.py cal_nivel TK3 60 <<<
    "TK4": (1.0, 0.0),      # >>> PREENCHER com: python ferramentas.py cal_nivel TK4 60 <<<
    "TK5": (1.0, 0.0),
    "TK6": (1.0, 0.0),
}

# Vazao: converte sinal bruto do FT para cm^3/s:  q [cm^3/s] = a * bruto + b.
#   - Se o FT ja le em cm^3/s: (1.0, 0.0)
#   - Se o FT le em L/min:     (16.6667, 0.0)
#   - Se o FT le em L/h:       (0.27778, 0.0)
CAL_VAZAO = {p: (16.6667, 0.0) for p in ["P1", "P2", "PA", "PB"]}

# Curva inversa das 4 bombas fisicas: converte vazao desejada [cm^3/s] em comando [%] (0 a 100%).
# Formato por bomba: (lista_vazoes_cm3s, lista_comandos_porcento).
# >>> COLE AQUI as curvas reais CAL_BOMBA levantadas com `python ferramentas.py curva_bomba`! <<<
#
# ATENCAO PARA BOMBAS BOAS E BOMBAS FRACAS:
#   - Cada bomba tem seu proprio teto real (ultimo valor da lista de vazoes em 100%).
#   - O sistema calcula automaticamente q1_max e q2_max a partir da bomba mais fraca de cada par:
#         q1_max = min( q_max(P1) / ALPHA1 ,  q_max(PA) / (1 - ALPHA1) )
#         q2_max = min( q_max(P2) / ALPHA2 ,  q_max(PB) / (1 - ALPHA2) )
#   - A lista de vazoes deve comecar em 0.0 e ser ESTRITAMENTE CRESCENTE (sem zona morta repetida).
CAL_BOMBA = {
    # "P1": ([0.0, 12.0, 26.0, 39.0, 48.0, 54.0],  [0.0, 25.0, 45.0, 65.0, 85.0, 100.0]),  # >>> SUBSTITUIR pela curva real de P1 <<<
    # "PA": ([0.0, 45.0, 105.0, 170.0, 230.0, 280.0], [0.0, 20.0, 40.0, 60.0, 80.0, 100.0]),  # >>> SUBSTITUIR pela curva real de PA <<<
    # "P2": ([0.0, 40.0, 95.0, 155.0, 210.0, 260.0],  [0.0, 20.0, 40.0, 60.0, 80.0, 100.0]),  # >>> SUBSTITUIR pela curva real de P2 <<<
    # "PB": ([0.0, 18.0, 40.0, 62.0, 80.0, 92.0],  [0.0, 25.0, 45.0, 65.0, 85.0, 100.0]),  # >>> SUBSTITUIR pela curva real de PB <<<
}
COMANDO_MIN, COMANDO_MAX = 0.0, 100.0   # Limites fisicos aceitos pelos tags BB-*.F_CV [%]

# =============================================================================================
# 4. MODELO FISICO NOMINAL (K_VALV FIXO DO TCC — NAO IDENTIFICAMOS VALVULAS!)
# =============================================================================================
D = 25.0                                                # Diametro interno de cada esfera [cm]
K_VALV = np.array([33.1, 33.1, 33.1, 33.1, 33.1, 33.1]) # Valores nominais fixos do TCC

# Divisao virtual de Johansson emulada pelas 4 bombas fisicas:
#   Bomba virtual 1 (q1) -> P1 recebe ALPHA1 * q1  (TK1) | PA recebe (1 - ALPHA1) * q1 (TK4)
#   Bomba virtual 2 (q2) -> P2 recebe ALPHA2 * q2  (TK2) | PB recebe (1 - ALPHA2) * q2 (TK3)
#
# DICA PARA BOMBAS FRACAS:
#   - Coloque a fracao MENOR na bomba mais fraca do par, mantendo ALPHA1 + ALPHA2 diferente de 1
#     (ex.: soma <= 0.80 para fase minima).
#   - Rode `python ferramentas.py checar_bombas` depois de colar CAL_BOMBA para ver qual bomba
#     e o gargalo e quais niveis maximos alcancaveis nos tanques controlados!
ALPHA1, ALPHA2 = 0.30, 0.40

# Vazoes virtuais de referencia [cm^3/s]: ponto de linearizacao do modelo interno do IHMPC
# e chute inicial dos estados nao medidos antes da primeira leitura. Se alguma bomba fraca
# limitar q1_max ou q2_max abaixo de U_REF, o `controle.py` reduz automaticamente o ponto
# de linearizacao para caber na capacidade real das bombas.
U_REF = np.array([200.0, 200.0])

# =============================================================================================
# 5. CONTROLADOR IHMPC (AMOSTRAGEM DE 1.0 s — ATIVO DESDE t = 0.0 s)
# =============================================================================================
M_HORIZONTE = 20            # Horizonte de controle (30 passos = 30 s; saida vai ao infinito via P)
RHO = 0.5                   # Peso do esforco de controle R_u (1.5 = suave; depois teste 0.5)
DU_MAX = 2.5                # Variacao maxima de q1 e q2 por segundo [cm^3/s] (evita trancos a 1 Hz)

# Programa de set-points [cm] na ordem de `TANQUES_CONTROLADOS`:
#   lista de (tempo_s, sp_primeiro_tk, sp_segundo_tk).
# O controlador IHMPC ja entra ativo em t = 0.0 s (sem etapa previa de aquecimento).
#   - Valores numericos em t = 0.0 s: o controlador ja parte buscando esse alvo desde o 1o segundo.
#   - (0.0, None, None): segura os niveis iniciais lidos na partida ate o proximo degrau.
# Ao vivo, voce tambem pode mudar o set-point gravando "13.0 15.0" no arquivo `sp.txt`.
SP_PROGRAMA = [
    (0.0, 12.5, 12.5),      # Ja inicia em malha fechada em t = 0 s buscando o set-point
    # (600.0, 14.0, 12.5),    # Segundo degrau moderado
]
SP_ARQUIVO = "sp.txt"

# =============================================================================================
# 6. ESTIMADOR EKF (AUTOMATICO A PARTIR DE `TANQUES_CONTROLADOS` | K_VALV FIXO | SEM VAZAMENTO)
# =============================================================================================
# Sensores usados pelo EKF:
#   - None = usa automaticamente os 2 tanques de `TANQUES_CONTROLADOS` (recomendado).
#   - Tambem aceita lista explicita, ex.: ["TK3", "TK4"] ou [2, 3].
EKF_MEDIDAS = None

# Estados integradores de offset do EKF (acao integral do IHMPC sem offset):
#   - None = usa automaticamente ["d<A>", "d<B>"] correspondentes a `TANQUES_CONTROLADOS`.
#            NAO sao vazamentos fisicos e NAO estimam constantes das valvulas!
#            Sao apenas dois termos integradores (cm^3/s) para zerar erro em regime permanente.
#   - []   = desliga totalmente a acao integral (testa modelo puro).
EKF_PARAMETROS = None

# Sintonias de covariancia do EKF (ajustadas para 1 leitura por segundo, SEM clip):
#   - O comando `python ferramentas.py cal_nivel TK3 60` mede o ruido real de 1 s e sugere `EKF_R`.
EKF_Q_H = 1e-4              # Incerteza do modelo fisico nos niveis [cm^2/s] (confia na fisica)
EKF_Q_THETA = {             # Velocidade de adaptacao dos integradores (suave -> filtra ruido pesado)
    "d": 0.35 ** 2,        # [cm^3/s]^2 por segundo para d1..d6
    "f_k": 5e-5,
    "f_b": 5e-5,
}
EKF_R = 18.0 ** 2           # Variancia do ruido de 1 leitura isolada [cm^2] (ajuste com cal_nivel)
EKF_P0_H = 1.0              # Incerteza inicial dos niveis [cm^2]
EKF_P0_THETA = {            # Incerteza inicial dos integradores (convergem em malha fechada)
    "d": 25.0 ** 2,
    "f_k": 0.30 ** 2,
    "f_b": 0.20 ** 2,
}

# Limites puramente numericos internos dos estados auxiliares (apenas protecao matematica)
D_INTEGR_MIN, D_INTEGR_MAX = -150.0, 150.0
FK_MIN, FK_MAX = 0.25, 4.0

# =============================================================================================
# 7. AVISO DE NIVEL ALTO (APENAS PRINT — NUNCA PARA O SISTEMA!) E DURACAO DO ENSAIO
# =============================================================================================
# REMOVIDA COMPLETAMENTE a protecao de transbordamento e qualquer desligamento automatico.
# O limiar abaixo serve EXCLUSIVAMENTE para imprimir um aviso no terminal quando o nivel
# estimado (x_hat) de algum tanque vigiado passar desse valor. O controle CONTINUA normalmente.
SENSORES_AVISO_ALTO = None      # None = vigia automaticamente `TANQUES_CONTROLADOS`
H_AVISO_ALTO = 22.5             # [cm] Apenas imprime aviso no terminal (NAO para as bombas!)

T_FINAL = 30*60.0                # [s] Duracao total do ensaio em malha fechada (25 min)
ARQUIVO_LOG = "log_ihmpc.csv"
