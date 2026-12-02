"""
Configuração única da aplicação do IHMPC na planta real de 6 tanques (LIC/EQ/UFRJ).

Tudo o que muda entre a simulação e a planta, ou entre um dia e outro, está aqui.
Os campos marcados com  >>> PREENCHER <<<  dependem da planta e precisam ser conferidos no laboratório.

Unidades: h [cm], q [cm^3/s], k [cm^2.5/s], t [s].
"""
import numpy as np

# =============================================================================================
# 1. MODO DE OPERAÇÃO
# =============================================================================================
MODO = "simulacao"          # "simulacao": planta simulada no próprio Python (para ensaiar)
                            # "opc": planta real via OPC UA

TEMPO_REAL = False          # True: espera Ts de verdade entre amostras (obrigatório com a planta real)
                            # False: na simulação, roda o mais rápido possível
FATOR_TEMPO = 1.0           # SÓ para ensaio com servidor_opc_simulado.py acelerado: a espera vira TS/FATOR_TEMPO.
                            # Com a planta real, deixe 1.0.

# =============================================================================================
# 2. OPC UA   >>> PREENCHER no laboratório (use opc_explorar.py para descobrir os NodeIds) <<<
# =============================================================================================
OPC_URL = "opc.tcp://localhost:4840"          # endereço do servidor OPC UA do SDCD / Arduino
OPC_USUARIO = None                            # ou "usuario"
OPC_SENHA = None                              # ou "senha"
OPC_TIMEOUT = 4.0                             # [s]

# Leitura: 6 níveis (sinal bruto do transmissor de pressão) e 4 vazões (medidores)
NODES_NIVEL = {                               # TK1..TK6
    "TK1": "ns=2;s=LT1", "TK2": "ns=2;s=LT2", "TK3": "ns=2;s=LT3",
    "TK4": "ns=2;s=LT4", "TK5": "ns=2;s=LT5", "TK6": "ns=2;s=LT6",
}
NODES_VAZAO = {                               # vazão de cada bomba física
    "P1": "ns=2;s=FT1",   # bomba que alimenta TK1
    "P2": "ns=2;s=FT2",   # bomba que alimenta TK2
    "PA": "ns=2;s=FTA",   # bomba que alimenta TK4 (parcela cruzada da bomba virtual 1)
    "PB": "ns=2;s=FTB",   # bomba que alimenta TK3 (parcela cruzada da bomba virtual 2)
}
# Escrita: comando das 4 bombas físicas
NODES_BOMBA = {
    "P1": "ns=2;s=PUMP1", "P2": "ns=2;s=PUMP2",
    "PA": "ns=2;s=PUMPA", "PB": "ns=2;s=PUMPB",
}
TIPO_COMANDO_OPC = "Double"                   # tipo da variável no servidor: "Double", "Float", "Int16", ...

# =============================================================================================
# 3. CALIBRAÇÕES   >>> PREENCHER com os ensaios (identificacao.py) <<<
# =============================================================================================
# Nível: h [cm] = a * bruto + b, por tanque. O TCC aponta um offset de cerca de +4,5 cm no sensor.
CAL_NIVEL = {tk: (1.0, 0.0) for tk in ["TK1", "TK2", "TK3", "TK4", "TK5", "TK6"]}

# Vazão: q [cm^3/s] = a * bruto + b, por medidor
CAL_VAZAO = {p: (1.0, 0.0) for p in ["P1", "P2", "PA", "PB"]}

# Bomba: comando (o que vai para o OPC, p. ex. % de potência) em função da vazão desejada.
# Tabela (vazão [cm^3/s], comando) por bomba, interpolada linearmente. Deve ser crescente.
# Valor provisório: linear, 379 cm^3/s a 100 %.
CAL_BOMBA = {p: ([0.0, 379.0], [0.0, 100.0]) for p in ["P1", "P2", "PA", "PB"]}
COMANDO_MIN, COMANDO_MAX = 0.0, 100.0         # faixa aceita pelo tag de comando

# =============================================================================================
# 4. MODELO (parâmetros nominais usados pelo controlador e pelo estimador)
# =============================================================================================
D = 25.0                                                  # diâmetro das esferas [cm]
K_VALV = np.array([33.1, 33.1, 33.1, 33.1, 33.1, 33.1])   # >>> PREENCHER com identificacao.py <<<
Q_BOMBA_MAX = 379.0                                       # vazão máxima de uma bomba física [cm^3/s]
Q_BOMBA_MAX_UTIL = 160.0                                  # limite usado pelo controlador por bomba física [cm^3/s]:
                                                          # uma esfera com a válvula toda aberta só escoa k*sqrt(D) ~ 165

# Configuração de Johansson emulada com 4 bombas
ALPHA1, ALPHA2 = 0.3, 0.4                                 # fração da bomba virtual 1 para TK1, da 2 para TK2

# Ponto de referência (linearização) = vazões das bombas virtuais com que a planta é estabilizada antes do automático
U_REF = np.array([130.0, 130.0])

# =============================================================================================
# 5. CONTROLADOR (IHMPC)
# =============================================================================================
TS = 5.0                    # período de amostragem [s]
M_HORIZONTE = 20            # horizonte de controle
RHO = 0.1                   # sintonia: tamanho de R_u em relação a Q_y (Seção 12 do notebook)
DU_MAX = 40.0               # variação máxima de cada bomba virtual por amostra [cm^3/s] (proteção)

# Set-points de (h3, h4) [cm]. Lista de (instante em s desde o início do automático, h3, h4).
# Durante a execução, o set-point também pode ser trocado escrevendo "h3 h4" no arquivo SP_ARQUIVO.
SP_PROGRAMA = [(0.0, None, None),     # None = manter o nível em que a planta estava ao ligar o automático
               (300.0, 14.0, 17.0),
               (900.0, 13.0, 18.5)]
SP_ARQUIVO = "sp.txt"

# =============================================================================================
# 6. ESTIMADOR: EKF (filtro de Kalman estendido) com estado aumentado [h1..h6, parâmetros]
# =============================================================================================
# Parâmetros que o modelo pode ter (valor nominal entre parênteses):
#   f_k1..f_k6 (1): fator do coeficiente de cada válvula,  k_i_real = f_ki * K_VALV[i]
#   f_b1, f_b2 (1): fator de ganho de cada bomba virtual,   q_real = f_b * q_comandado
#   delta3, delta4 (0): vazamento [cm^3/s] saindo de TK3 / TK4 (distúrbio não medido)
# Escolha quais são ESTIMADOS. Os outros ficam no valor nominal.
#  - Para operar a planta: os 6 fatores de válvula. São tantos parâmetros quantas medidas, e então o EKF
#    reproduz as 6 medidas em regime e o offset é zero qualquer que seja a origem do erro (bomba, válvula,
#    vazamento): o erro aparece como um "k efetivo" diferente.
#  - Como na tarefa do VdV (Seção 13 do notebook): ["f_k3", "f_b2", "delta4"]. Só zera o offset se o erro
#    da planta tiver essa estrutura.
EKF_PARAMETROS = ["f_k1", "f_k2", "f_k3", "f_k4", "f_k5", "f_k6"]

# Níveis usados como medida (índices 0..5 = TK1..TK6). Se os sensores de TK1/TK2 estiverem fora da faixa
# útil (nível < ~4 cm), tire-os daqui; nesse caso f_k1 e f_k2 deixam de ser observáveis: tire-os de EKF_PARAMETROS.
EKF_MEDIDAS = [0, 1, 2, 3, 4, 5]

EKF_Q_H = 1e-4              # variância do ruído de processo nos níveis [cm^2] por amostra
EKF_Q_THETA = {"f_k": 1e-5, "f_b": 1e-5, "delta": 0.2 ** 2}   # caminhada aleatória dos parâmetros, por amostra
EKF_R = 0.05 ** 2           # variância do ruído de medição dos níveis [cm^2]
EKF_P0_H = 0.1              # incerteza inicial dos níveis [cm^2]
EKF_P0_THETA = {"f_k": 0.1 ** 2, "f_b": 0.1 ** 2, "delta": 10.0 ** 2}

# =============================================================================================
# 7. SEGURANÇA
# =============================================================================================
H_ALARME_ALTO = 23.0        # [cm] acima disso em qualquer tanque: bombas a zero e fim do automático
H_ALARME_BAIXO = -1.0       # [cm] abaixo disso: leitura suspeita (sensor desconectado?)
MAX_FALHAS_LEITURA = 3      # leituras OPC seguidas com erro antes de desligar
T_MANUAL = 120.0            # [s] tempo em manual (bombas em U_REF) antes de ligar o automático
T_FINAL = 1800.0            # [s] duração total do experimento
ARQUIVO_LOG = "log_ihmpc.csv"

# =============================================================================================
# 8. PLANTA SIMULADA (só para MODO = "simulacao"): diferenças propositais em relação ao modelo
# =============================================================================================
SIM_K_REAL = K_VALV * np.array([0.95, 1.05, 1.08, 0.92, 1.0, 1.0])   # válvulas "reais" diferentes do modelo
SIM_RUIDO_NIVEL = 0.05      # desvio-padrão do ruído dos sensores de nível [cm]
SIM_RUIDO_VAZAO = 1.0       # desvio-padrão do ruído dos medidores de vazão [cm^3/s]
SIM_EXPOENTE_BOMBA = 1.15   # vazão real = Q_BOMBA_MAX * (comando/100)^expoente  (curva não linear da bomba)
SIM_H0 = None               # estado inicial; None = estacionário de U_REF com as válvulas reais
SIM_VAZAMENTO_TK4 = [(1200.0, 10.0)]   # lista de (t [s], vazão [cm^3/s]) de um vazamento não medido no TK4 (vazia = sem)
