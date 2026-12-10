"""
Arquivo unico de configuracao do projeto IHMPC nos 6 tanques esfericos (LIC/EQ/UFRJ).

Regra KISS (Keep It Simple):
    Este e o UNICO arquivo que voce precisa editar no laboratorio.
    Toda a logica de comunicacao, estimacao, controle e graficos le as constantes daqui.

Decisoes de projeto desta versao:
    1. Sensores de nivel (PT): usamos APENAS TK3 e TK4 (variaveis controladas).
       - Os PTs apresentam oscilacao muito alta (podendo passar de +30 e cair abaixo de -50
         em leituras isoladas). Por isso fazemos uma RAJADA de leituras rapidas com MEDIA
         APARADA (descarta extremos das duas pontas e tira a media do miolo) apos um atraso
         pos-escrita para amortecer vibracao da bomba/mangueira.
       - NUNCA aplicamos clip nas medicoes (clipar ruido grande cria vies permanente).
       - A calibracao `cal_nivel` mede automaticamente o ruido real do dia e sugere `EKF_R`.
    2. SEM protecao de transbordamento e SEM parada automatica:
       - Nenhuma trava de seguranca desliga as bombas ou encerra o experimento.
       - O aviso de nivel alto (`H_AVISO_ALTO`) gera APENAS um `print` no terminal.
       - O sistema so para ao terminar `T_FINAL` ou quando o operador apertar `Ctrl+C`.
    3. Bombas boas e bombas quase sem vazao mesmo em 100%:
       - Os limites das bombas virtuais (q1_max, q2_max) sao calculados AUTOMATICAMENTE
         a partir da vazao maxima real de cada bomba fisica cadastrada em `CAL_BOMBA`.
       - Nao ha teto artificial de transbordamento: o controlador enxerga exatamente o
         gargalo de cada bomba fraca e respeita esse limite no problema de otimizacao (QP).
    4. SEM vazamentos e SEM identificacao experimental de `K_VALV`:
       - Mantemos `K_VALV = 33.1` fixo do TCC (nao estimamos constantes de valvula).
       - O EKF usa dois integradores de offset (`d3`, `d4` em cm^3/s) apenas como acao
         integral (equivalente ao termo I de um PID) para garantir erro estacionario ZERO
         em TK3 e TK4 mesmo com erro de escala de bomba/FT ou pequena diferenca de valvula.
         Eles NAO representam vazamentos fisicos nos tanques.

Unidades internas do modelo:
    - Niveis h: cm
    - Vazoes q: cm^3/s
    - Coeficientes nominais de valvula k: cm^2.5/s  (Q = k * sqrt(h))
    - Tempo t: s
"""
import numpy as np

# =============================================================================================
# 1. MODO DE OPERACAO
# =============================================================================================
MODO = "simulacao"          # "simulacao": testa tudo offline no simulador realista
                            # "opc": conecta na bancada real via OPC DA (OpenOPC / iFIX)

TEMPO_REAL = False          # True: espera TS segundos de relogio entre amostras (OBRIGATORIO no "opc")
                            # False: na simulacao, roda o mais rapido possivel (sem esperar relogio)

# =============================================================================================
# 2. CONEXAO OPC DA (OpenOPC / Intellution iFIX no Windows Server 2012 R2, Python 3.8)
# =============================================================================================
OPC_HOST = "192.168.164.107"            # IP da maquina do iFIX (deixe "" se usar "IP::Servidor" abaixo)
OPC_SERVER = "Intellution.OPCiFIX.1"    # Nome do servidor OPC DA (python ferramentas.py listar_opc --servidores)
OPC_TIMEOUT = 4.0                       # Tempo limite [s]

PREFIXO = "EQ_IFIX"               # No raiz da arvore de tags no iFIX

# Tags de LEITURA dos 6 transmissores de pressao/nivel (PT)
# Convencao do modelo: TK1, TK2 = topo | TK3, TK4 = meio (controlados) | TK5, TK6 = base
TAGS_NIVEL = {
    "TK1": f"{PREFIXO}.PT-1001.F_CV",
    "TK2": f"{PREFIXO}.PT-2001.F_CV",
    "TK3": f"{PREFIXO}.PT-1002.F_CV",   # <--- SENSOR ESSENCIAL (variavel controlada h3)
    "TK4": f"{PREFIXO}.PT-2002.F_CV",   # <--- SENSOR ESSENCIAL (variavel controlada h4)
    "TK5": f"{PREFIXO}.PT-1003.F_CV",
    "TK6": f"{PREFIXO}.PT-2003.F_CV",
}

# Tags de LEITURA dos 4 medidores de vazao (FT) - usados para levantar CAL_BOMBA e para log
TAGS_VAZAO = {
    "P1": f"{PREFIXO}.FT-1001.F_CV",    # bomba fisica que alimenta TK1 (parcela alpha1 de q1)
    "P2": f"{PREFIXO}.FT-2001.F_CV",    # bomba fisica que alimenta TK2 (parcela alpha2 de q2)
    "PA": f"{PREFIXO}.FT-1002.F_CV",    # bomba fisica que alimenta TK4 (parcela 1-alpha1 de q1)
    "PB": f"{PREFIXO}.FT-2002.F_CV",    # bomba fisica que alimenta TK3 (parcela 1-alpha2 de q2)
}

# Tags de ESCRITA do comando [%] das 4 bombas fisicas (BB)
TAGS_BOMBA = {
    "P1": f"{PREFIXO}.BB-1001.F_CV",
    "P2": f"{PREFIXO}.BB-2001.F_CV",
    "PA": f"{PREFIXO}.BB-1002.F_CV",
    "PB": f"{PREFIXO}.BB-2002.F_CV",
}

# =============================================================================================
# 3. CALIBRACOES  >>> EDITAR COM OS RESULTADOS DO LABORATORIO <<<
# =============================================================================================
# Nivel: converte sinal bruto do PT em centimetros reais pela reta  h [cm] = a * bruto + b.
# Calibre APENAS TK3 e TK4 com coleta longa (60 = 60 segundos coletando amostras em cada ponto):
#     python ferramentas.py cal_nivel TK3 60
#     python ferramentas.py cal_nivel TK4 60
# Os outros 4 tanques ficam em (1.0, 0.0) porque nao entram no EKF.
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
CAL_VAZAO = {p: (1.0, 0.0) for p in ["P1", "P2", "PA", "PB"]}

# Curva inversa das 4 bombas fisicas: converte vazao desejada [cm^3/s] em comando [%] (0 a 100%).
# Formato por bomba: (lista_vazoes_cm3s, lista_comandos_porcento).
# >>> COLE AQUI as curvas reais CAL_BOMBA levantadas na bancada! <<<
#
# ATENCAO PARA BOMBAS BOAS E BOMBAS FRACAS:
#   - Cada bomba tem seu proprio teto real (ultimo valor da lista de vazoes em 100%).
#   - O sistema calcula automaticamente q1_max e q2_max a partir da bomba mais fraca de cada par:
#         q1_max = min( q_max(P1) / ALPHA1 ,  q_max(PA) / (1 - ALPHA1) )
#         q2_max = min( q_max(P2) / ALPHA2 ,  q_max(PB) / (1 - ALPHA2) )
#   - A lista de vazoes deve comecar em 0.0 e ser ESTRITAMENTE CRESCENTE (sem zona morta repetida).
#   - Exemplo abaixo ja representa uma bancada mista (P1 e PB bem mais fracas que PA e P2)
#     para testar esse cenario na simulacao. No laboratorio, substitua pelas suas curvas reais!
CAL_BOMBA = {
    "P1": ([0.0, 12.0, 26.0, 39.0, 48.0, 54.0],  [0.0, 25.0, 45.0, 65.0, 85.0, 100.0]),  # exemplo: bomba fraca
    "PA": ([0.0, 45.0, 105.0, 170.0, 230.0, 280.0], [0.0, 20.0, 40.0, 60.0, 80.0, 100.0]),  # exemplo: bomba boa
    "P2": ([0.0, 40.0, 95.0, 155.0, 210.0, 260.0],  [0.0, 20.0, 40.0, 60.0, 80.0, 100.0]),  # exemplo: bomba boa
    "PB": ([0.0, 18.0, 40.0, 62.0, 80.0, 92.0],  [0.0, 25.0, 45.0, 65.0, 85.0, 100.0]),  # exemplo: bomba fraca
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
#     e o gargalo e quais niveis maximos (h3, h4) a bancada consegue atingir!
ALPHA1, ALPHA2 = 0.30, 0.40

# Vazoes virtuais de referencia [cm^3/s]: ponto de linearizacao e vazao fixa durante o aquecimento
# inicial em malha aberta. Se alguma bomba fraca limitar q1_max ou q2_max abaixo de U_REF,
# o `controle.py` avisa e reduz automaticamente o comando de aquecimento para caber na bomba.
U_REF = np.array([115.0, 115.0])

# =============================================================================================
# 5. TEMPORIZACAO E FILTRO ANTI-RUIDO / ANTI-VIBRACAO NA LEITURA
# =============================================================================================
TS = 6.0                    # Periodo de amostragem do controlador [s]
ATRASO_POS_ESCRITA = 2.5    # [s] Espera apos alterar comando da bomba antes de comecar a ler
                            # (deixa a bomba estabilizar e a vibracao da mangueira dissipar)
LEITURAS_POR_AMOSTRA = 15   # Leituras rapidas feitas dentro de cada ciclo (janela restante de TS)
FRACAO_APARADA = 0.20       # Media aparada: descarta 20% menores e 20% maiores da rajada
                            # (de 15 leituras, remove os 3 menores e 3 maiores picos extremos
                            #  — como leituras > +30 ou < -50 — e tira a media das 9 centrais,
                            #  SEM aplicar clip e SEM criar vies!)

# =============================================================================================
# 6. CONTROLADOR IHMPC (CONSERVADOR E SUAVE PARA SENSORES MUITO RUIDOSOS)
# =============================================================================================
M_HORIZONTE = 20            # Horizonte de controle (passos futuros otimizados no QP)
RHO = 1.5                   # Peso do esforco de controle R_u (1.5 = bem suave; depois teste 0.5)
DU_MAX = 12.0               # Variacao maxima de q1 e q2 por amostra [cm^3/s] (evita trancos)

# Programa de set-points de (h3, h4) [cm]: lista de (tempo_em_ihmpc_s, sp_h3, sp_h4).
# None no primeiro item = entrada sem salto (segura o nivel filtrado atual ao ligar o IHMPC).
# Ao vivo, voce tambem pode mudar o set-point gravando "13.0 15.0" no arquivo `sp.txt`.
SP_PROGRAMA = [
    (0.0, None, None),      # Entrada sem salto ao sair do aquecimento inicial
    (30.0, 12.5, 15.0),    # Primeiro degrau dentro da capacidade real das bombas
    # (720.0, 14.0, 12.5),    # Segundo degrau moderado
]
SP_ARQUIVO = "sp.txt"

# =============================================================================================
# 7. ESTIMADOR EKF (APENAS TK3 E TK4 MEDIDOS | SEM ESTIMAR K_VALV | SEM VAZAMENTO)
# =============================================================================================
# Sensores usados pelo EKF (indices 0..5 = TK1..TK6): APENAS TK3 (2) e TK4 (3).
EKF_MEDIDAS = [2, 3]

# Estados integradores de offset do EKF (acao integral do IHMPC sem offset):
#   - ["d3", "d4"]: NAO sao vazamentos fisicos e NAO estimam constantes das valvulas!
#                   Sao apenas dois termos integradores de balanco (em cm^3/s) para zerar o
#                   erro em regime permanente em h3 e h4 caso haja pequena diferenca entre o
#                   modelo nominal (K_VALV=33.1 + CAL_BOMBA) e a planta real.
#   - Se quiser desligar totalmente a acao integral e testar o modelo puro, use: []
EKF_PARAMETROS = ["d3", "d4"]

# Sintonias de covariancia do EKF:
#   - EKF_R deve refletir a variancia da RAJADA (apos media aparada), NAO de 1 leitura isolada.
#   - O comando `python ferramentas.py cal_nivel TK3 60` calcula e imprime o `EKF_R` sugerido.
EKF_Q_H = 1e-4              # Incerteza do modelo fisico nos niveis [cm^2/amostra] (confia na fisica)
EKF_Q_THETA = {             # Velocidade de adaptacao dos integradores (suave -> filtra ruido pesado)
    "d": 0.08 ** 2,         # [cm^3/s]^2 por amostra para d3 e d4
    "f_k": 2e-6,
    "f_b": 2e-6,
}
EKF_R = 6.5 ** 2            # Variancia do ruido da RAJADA [cm^2] (ajuste com o resultado do cal_nivel)
EKF_P0_H = 1.0              # Incerteza inicial dos niveis [cm^2]
EKF_P0_THETA = {            # Incerteza inicial dos integradores (convergem durante o aquecimento)
    "d": 25.0 ** 2,
    "f_k": 0.30 ** 2,
    "f_b": 0.20 ** 2,
}

# Limites puramente numericos internos dos estados auxiliares (apenas protecao matematica)
D_INTEGR_MIN, D_INTEGR_MAX = -150.0, 150.0
FK_MIN, FK_MAX = 0.25, 4.0

# =============================================================================================
# 8. AVISO DE NIVEL ALTO (APENAS PRINT — NUNCA PARA O SISTEMA!) E TEMPOS DO ENSAIO
# =============================================================================================
# REMOVIDA COMPLETAMENTE a protecao de transbordamento e qualquer desligamento automatico.
# O limiar abaixo serve EXCLUSIVAMENTE para imprimir um aviso no terminal quando o nivel
# estimado (x_hat) de TK3 ou TK4 passar desse valor. O controle CONTINUA normalmente.
SENSORES_AVISO_ALTO = [2, 3]    # TK3 e TK4
H_AVISO_ALTO = 22.5             # [cm] Apenas imprime aviso no terminal (NAO para as bombas!)

# Tempo de aquecimento inicial em MALHA ABERTA [s]:
# Durante esses primeiros 300 s (5 min), o PROPRIO script Python mantem as bombas em vazao
# constante (U_REF), sem voce precisar operar nada manualmente! Isso serve para o EKF filtrar
# o ruido extremo inicial e estabilizar as estimativas antes de ligar o controle IHMPC.
T_AQUECIMENTO = 100.0           # [s] (5 min de aquecimento automatico em malha aberta)
T_FINAL = 3*60.0                # [s] Duracao total do ensaio (25 min)
ARQUIVO_LOG = "log_ihmpc.csv"

# =============================================================================================
# 9. SIMULADOR REALISTA (USADO APENAS QUANDO MODO = "simulacao")
#    - SEM vazamentos nos tanques
#    - Bombas boas e bombas quase sem vazao em 100% (usa CAL_BOMBA + erro de escala real)
#    - Ruido extremo com picos esporadicos passando de +30 e caindo abaixo de -50
# =============================================================================================
SIM_K_REAL = np.array([31.5, 34.5, 30.8, 35.2, 32.0, 34.0])   # Leve diferenca real frente a 33.1 do TCC
SIM_ESCALA_BOMBA = {"P1": 0.90, "PA": 0.92, "P2": 1.08, "PB": 0.88}  # Erro multiplicativo real das bombas
SIM_EXPOENTE_BOMBA = 1.08       # Leve nao linearidade residual alem da tabela CAL_BOMBA
SIM_RUIDO_NIVEL = 18.0          # Desvio-padrao base de 1 leitura isolada [cm]
SIM_PROB_PICO = 0.08            # 8% das leituras isoladas sofrem pico severo (ex.: > +30 ou < -50)
SIM_AMPLITUDE_PICO = 65.0       # Amplitude tipica dos picos isolados [cm]
SIM_RUIDO_VAZAO = 1.5           # Ruido nos medidores FT [cm^3/s]
SIM_ACOPLAMENTO_MANGUEIRA = 0.015  # Artefato instantaneo de mangueira quando a vazao varia
SIM_SENSORES_QUEBRADOS = [0, 1, 4, 5]  # TK1, TK2, TK5, TK6 nao usados (podem dar leituras caoticas)
SIM_H0 = None                   # None = comeca no estacionario real da vazao inicial
