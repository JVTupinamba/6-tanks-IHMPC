"""
Fisica da planta de 6 tanques esfericos e camada de comunicacao (OPC DA ou Simulador).

Unifica em um unico arquivo:
    1. Modelo fisico nao linear (EDOs, estado estacionario, alvo, linearizacao, ZOH, mincond).
    2. Classe `Conversor`: aplica `CAL_NIVEL`, `CAL_VAZAO`, `CAL_BOMBA`, calcula os limites
       reais das bombas virtuais respeitando bombas boas e bombas fracas (quase sem vazao em 100%)
       e fornece diagnostico de gargalo/alcance.
    3. Classe `TagsOPC`: cliente OPC DA (OpenOPC / iFIX) tolerante a falhas pontuais.
    4. Classe `TagsSimulados`: simulador realista sem vazamentos, com bombas boas e fracas e
       ruido extremo (picos acima de +30 e abaixo de -50).
    5. Funcoes `media_aparada` e `ler_rajada` (sem clip e imunes a NaN/picos isolados).
"""
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import minimize

import config as cfg

TANQUES = ["TK1", "TK2", "TK3", "TK4", "TK5", "TK6"]
BOMBAS = ["P1", "P2", "PA", "PB"]

# Matriz de saida C: seleciona as duas variaveis controladas y = [h3, h4]^T
C_SAIDA = np.zeros((2, 6))
C_SAIDA[0, 2] = 1.0  # h3 (TK3)
C_SAIDA[1, 3] = 1.0  # h4 (TK4)

# Vetor completo de parametros auxiliares do modelo (10 posicoes):
#   0..5 : f_k1..f_k6 (mantidos fixos em 1.0 -> nao estimamos constantes das valvulas)
#   6..7 : f_b1, f_b2 (mantidos fixos em 1.0 por padrao)
#   8..9 : d3, d4     (integradores de offset em cm^3/s para erro estacionario zero em TK3/TK4)
NOMES_THETA = [
    "f_k1", "f_k2", "f_k3", "f_k4", "f_k5", "f_k6",
    "f_b1", "f_b2", "d3", "d4",
]
THETA_NOMINAL = np.array([1.0] * 8 + [0.0, 0.0], dtype=float)


# =============================================================================================
# PARTE 1: MODELO FISICO DOS 6 TANQUES ESFERICOS E CONTAS LINEARES DO IHMPC
# =============================================================================================
def edos_theta(h, q, alpha, k, D, theta):
    """
    Calcula as derivadas temporais dh/dt [cm/s] dos 6 tanques esfericos.

    Balanco de massa por esfera i:
        A(h_i) * dh_i/dt = q_entra_i - f_ki * k_i * sqrt(h_i) - d_i
    onde A(h_i) = pi * h_i * (D - h_i) e a area circular na altura h_i, e d_3, d_4 sao
    os termos integradores de offset do EKF (zeros na planta fisica nominal).
    """
    a1, a2 = alpha
    fk = theta[:6]
    fb1, fb2 = theta[6], theta[7]
    d3, d4 = theta[8], theta[9]

    hp = np.clip(h, 1e-3, D - 1e-3)
    A = np.pi * hp * (D - hp)

    qout = fk * k * np.sqrt(hp)
    q1, q2 = fb1 * q[0], fb2 * q[1]

    qin = np.array([
        a1 * q1,
        a2 * q2,
        qout[0] + (1.0 - a2) * q2,
        qout[1] + (1.0 - a1) * q1,
        qout[2],
        qout[3],
    ], dtype=float)

    qsai = qout.copy()
    qsai[2] += d3
    qsai[3] += d4
    return (qin - qsai) / A


def estacionario_theta(q, alpha, k, theta):
    """Calcula o estado estacionario h_ee [cm] para vazoes virtuais constantes q."""
    a1, a2 = alpha
    fk = theta[:6]
    fb1, fb2 = theta[6], theta[7]
    d3, d4 = theta[8], theta[9]

    Q1 = a1 * fb1 * q[0]
    Q2 = a2 * fb2 * q[1]
    Q3 = Q1 + (1.0 - a2) * fb2 * q[1] - d3
    Q4 = Q2 + (1.0 - a1) * fb1 * q[0] - d4
    # TK5 e TK6 recebem a vazao real que escoa pelas valvulas de TK3 e TK4 (Q3 e Q4)
    Q = np.array([Q1, Q2, Q3, Q4, Q3, Q4], dtype=float)
    return (np.maximum(Q, 0.0) / (fk * k)) ** 2


def estacionario(q, alpha, k):
    """Atalho para o estado estacionario nominal (todos os parametros em THETA_NOMINAL)."""
    return estacionario_theta(q, alpha, k, THETA_NOMINAL)


def alvo_theta(sp, alpha, k, theta, u_lo, u_hi):
    """
    Calcula o ponto de equilibrio alvo (x_s, u_s) para levar (h3, h4) ao set-point `sp`.

    Respeita os limites reais [u_lo, u_hi] impostos pelas bombas fisicas (incluindo bombas
    fracas!). Se o set-point exigir mais vazao do que alguma bomba consegue entregar em 100%,
    projeta automaticamente no equilibrio alcancavel mais proximo dentro de [u_lo, u_hi].
    """
    a1, a2 = alpha
    fk = theta[:6]
    fb1, fb2 = theta[6], theta[7]
    d3, d4 = theta[8], theta[9]

    M = np.array([
        [a1 * fb1, (1.0 - a2) * fb2],
        [(1.0 - a1) * fb1, a2 * fb2],
    ], dtype=float)
    rhs = np.array([
        fk[2] * k[2] * np.sqrt(max(float(sp[0]), 1e-4)) + d3,
        fk[3] * k[3] * np.sqrt(max(float(sp[1]), 1e-4)) + d4,
    ], dtype=float)

    u_s = np.linalg.solve(M, rhs)
    if np.all(u_s >= u_lo) and np.all(u_s <= u_hi):
        return estacionario_theta(u_s, alpha, k, theta), u_s, True

    # Set-point fora do envelope real das bombas -> encontra o melhor alvo viavel
    sp_arr = np.asarray(sp, dtype=float)

    def erro(q_cand):
        y_cand = C_SAIDA @ estacionario_theta(q_cand, alpha, k, theta)
        return float(np.sum((y_cand - sp_arr) ** 2))

    res = minimize(
        erro,
        np.clip(u_s, u_lo, u_hi),
        method="L-BFGS-B",
        bounds=list(zip(u_lo, u_hi)),
    )
    return estacionario_theta(res.x, alpha, k, theta), res.x, False


def linearizar(h_ee, alpha, k, D):
    """Calcula as matrizes Jacobianas (A, B) do modelo continuo nominal no equilibrio h_ee."""
    a1, a2 = alpha
    h_seg = np.clip(np.asarray(h_ee, dtype=float), 0.5, D - 0.5)
    At = np.pi * h_seg * (D - h_seg)
    Kg = 2.0 * np.sqrt(h_seg) / k
    tau = At * Kg

    A = np.diag(-1.0 / tau)
    for destino, origem in ((2, 0), (3, 1), (4, 2), (5, 3)):
        A[destino, origem] = Kg[destino] / (Kg[origem] * tau[destino])

    B = np.zeros((6, 2), dtype=float)
    B[0, 0] = a1 / At[0]
    B[1, 1] = a2 / At[1]
    B[2, 1] = (1.0 - a2) / At[2]
    B[3, 0] = (1.0 - a1) / At[3]
    return A, B


def zoh(A, B, dt):
    """Discretiza o sistema continuo (A, B) por segurador de ordem zero (ZOH) com passo dt."""
    n, nu = B.shape
    M = np.zeros((n + nu, n + nu), dtype=float)
    M[:n, :n] = A
    M[:n, n:] = B
    E = expm(M * dt)
    return E[:n, :n], E[:n, n:]


def mincond(G):
    """Calcula o escalonamento diagonal otimo de G(0) para os pesos Q_y e R_u do IHMPC."""
    n = G.shape[0]
    Ginv = np.linalg.inv(G)

    def ub(z):
        d1, d2 = np.exp(z[:n]), np.exp(z[n:])
        top = np.diag(d1) @ Ginv @ np.diag(1.0 / d2)
        bot = np.diag(d2) @ G @ np.diag(1.0 / d1)
        return max(np.linalg.norm(top, 2), np.linalg.norm(bot, 2))

    melhor = min(
        (
            minimize(
                ub,
                np.random.default_rng(s).normal(size=2 * n),
                method="Nelder-Mead",
                options=dict(xatol=1e-12, fatol=1e-14, maxiter=40000),
            )
            for s in range(8)
        ),
        key=lambda r: r.fun,
    )
    Dv = np.exp(melhor.x)
    Dv = Dv / Dv[-1]
    return float(melhor.fun ** 2), Dv[n:], 1.0 / Dv[:n]


# =============================================================================================
# PARTE 2: CONVERSAO DE UNIDADES E MAPEAMENTO VIRTUAL <-> FISICO (COM BOMBAS BOAS E FRACAS)
# =============================================================================================
class Conversor:
    """
    Traduz sinais brutos do iFIX para unidades de engenharia e vice-versa.

    Importante para bancadas com bombas boas e bombas quase sem vazao em 100%:
      - `limites_virtuais()` deriva q1_max e q2_max DIRETAMENTE do maximo real de cada bomba
        em `cfg.CAL_BOMBA` (sem teto artificial de transbordamento).
      - Assim, a bomba fraca de cada par define o teto exato do QP do IHMPC, evitando que o
        controlador peca vazoes impossiveis que quebrariam a razao (ALPHA1, ALPHA2).
    """

    def __init__(self, alpha1=cfg.ALPHA1, alpha2=cfg.ALPHA2):
        self.a1 = float(alpha1)
        self.a2 = float(alpha2)

    def niveis_cm(self, bruto):
        """Converte dicionario bruto dos PTs -> vetor de 6 niveis [cm] SEM aplicar clip."""
        return np.array(
            [cfg.CAL_NIVEL[tk][0] * bruto[tk] + cfg.CAL_NIVEL[tk][1] for tk in TANQUES],
            dtype=float,
        )

    def vazoes_cm3s(self, bruto):
        """Converte dicionario bruto dos FTs -> vazoes em cm^3/s."""
        return {
            p: float(cfg.CAL_VAZAO[p][0] * bruto[p] + cfg.CAL_VAZAO[p][1])
            for p in BOMBAS
        }

    def q_virtual_medido(self, vazoes):
        """Soma as 4 vazoes fisicas medidas para obter [q1_med, q2_med] em cm^3/s."""
        return np.array([vazoes["P1"] + vazoes["PA"], vazoes["P2"] + vazoes["PB"]], dtype=float)

    def alpha_medido(self, vazoes):
        """Calcula os alfas efetivos medidos pelos FTs (diagnostico no log)."""
        q = self.q_virtual_medido(vazoes)
        a1_m = vazoes["P1"] / q[0] if q[0] > 1.0 else np.nan
        a2_m = vazoes["P2"] / q[1] if q[1] > 1.0 else np.nan
        return np.array([a1_m, a2_m], dtype=float)

    def virtual_para_fisicas(self, q):
        """
        Distribui as 2 vazoes virtuais (q1, q2) nas 4 bombas fisicas [cm^3/s]:
            P1 -> TK1: alpha1 * q1         |  PA -> TK4: (1 - alpha1) * q1
            P2 -> TK2: alpha2 * q2         |  PB -> TK3: (1 - alpha2) * q2
        """
        return {
            "P1": float(self.a1 * q[0]),
            "PA": float((1.0 - self.a1) * q[0]),
            "P2": float(self.a2 * q[1]),
            "PB": float((1.0 - self.a2) * q[1]),
        }

    def comando(self, vazoes_fisicas):
        """Converte vazoes fisicas desejadas [cm^3/s] em comando [%] via `cfg.CAL_BOMBA`."""
        out = {}
        for p, qf in vazoes_fisicas.items():
            qs, cs = cfg.CAL_BOMBA[p]
            val = float(np.interp(qf, qs, cs))
            out[p] = float(np.clip(val, cfg.COMANDO_MIN, cfg.COMANDO_MAX))
        return out

    def q_max_fisicas(self):
        """Retorna a vazao maxima real [cm^3/s] de cada bomba fisica segundo `cfg.CAL_BOMBA`."""
        return {p: float(max(cfg.CAL_BOMBA[p][0])) for p in BOMBAS}

    def limites_virtuais(self):
        """
        Calcula os limites reais [u_min, u_max] das bombas virtuais (q1, q2) em cm^3/s,
        respeitando INDIVIDUALMENTE a vazao maxima de cada bomba fisica em `CAL_BOMBA`.

        Formula exata:
            q1_max = min( q_max(P1) / alpha1 , q_max(PA) / (1 - alpha1) )
            q2_max = min( q_max(P2) / alpha2 , q_max(PB) / (1 - alpha2) )
        """
        qm = self.q_max_fisicas()
        q1_por_p1 = qm["P1"] / self.a1 if self.a1 > 1e-9 else float("inf")
        q1_por_pa = qm["PA"] / (1.0 - self.a1) if (1.0 - self.a1) > 1e-9 else float("inf")
        q2_por_p2 = qm["P2"] / self.a2 if self.a2 > 1e-9 else float("inf")
        q2_por_pb = qm["PB"] / (1.0 - self.a2) if (1.0 - self.a2) > 1e-9 else float("inf")
        qmax1 = max(0.0, min(q1_por_p1, q1_por_pa))
        qmax2 = max(0.0, min(q2_por_p2, q2_por_pb))
        return np.array([0.0, 0.0], dtype=float), np.array([qmax1, qmax2], dtype=float)

    def diagnostico_bombas(self):
        """
        Resume a capacidade real de cada bomba fisica, aponta qual bomba limita q1 e q2
        e calcula os niveis estacionarios nominais maximos alcancaveis em TK3 e TK4.
        """
        qm = self.q_max_fisicas()
        _, u_max = self.limites_virtuais()

        lim_p1 = qm["P1"] / self.a1 if self.a1 > 1e-9 else float("inf")
        lim_pa = qm["PA"] / (1.0 - self.a1) if (1.0 - self.a1) > 1e-9 else float("inf")
        gargalo_q1 = "P1" if lim_p1 <= lim_pa else "PA"

        lim_p2 = qm["P2"] / self.a2 if self.a2 > 1e-9 else float("inf")
        lim_pb = qm["PB"] / (1.0 - self.a2) if (1.0 - self.a2) > 1e-9 else float("inf")
        gargalo_q2 = "P2" if lim_p2 <= lim_pb else "PB"

        h_max_nom = estacionario(u_max, (self.a1, self.a2), cfg.K_VALV)
        return dict(
            q_max_fisicas=qm,
            u_max=u_max,
            gargalo_q1=gargalo_q1,
            gargalo_q2=gargalo_q2,
            h_max_nominal=h_max_nom,
        )


# =============================================================================================
# PARTE 3: FILTRO DE RAJADA (MEDIA APARADA IMUNE A PICOS EXTREMOS E NaN)
# =============================================================================================
def media_aparada(valores, fracao=cfg.FRACAO_APARADA):
    """
    Calcula a media aparada (trimmed mean) de uma sequencia numerica, ignorando NaN/Inf.

    Ordena as amostras finitas, descarta `fracao` dos menores e `fracao` dos maiores valores
    (eliminando picos extremos como > +30 ou < -50) e faz a media do miolo SEM aplicar clip!
    """
    arr = np.asarray(valores, dtype=float)
    arr = arr[np.isfinite(arr)]
    n = len(arr)
    if n == 0:
        return float("nan")
    arr = np.sort(arr)
    corte = int(np.floor(n * fracao))
    if 2 * corte >= n:
        return float(np.median(arr))
    return float(np.mean(arr[corte:n - corte]))


def ler_rajada(planta, n_leituras=cfg.LEITURAS_POR_AMOSTRA, janela_s=0.0, fracao=cfg.FRACAO_APARADA):
    """
    Executa `n_leituras` leituras consecutivas na planta e devolve a media aparada por tag.

    Retorna:
        bruto_filtrado : dict {chave: float} - media aparada de cada tag.
        desvio_bruto   : dict {chave: float} - desvio-padrao dentro da rajada.
        extremos       : dict {chave: (min, max)} - menor e maior leitura bruta da rajada.
    """
    n_leituras = max(1, int(n_leituras))
    esperar_relogio = (cfg.MODO == "opc" or cfg.TEMPO_REAL) and (janela_s > 0.0) and (n_leituras > 1)
    dt_passo = janela_s / (n_leituras - 1) if esperar_relogio else 0.0

    historico = {}
    t0 = time.monotonic()
    for k in range(n_leituras):
        leitura = planta.ler()
        for chave, val in leitura.items():
            historico.setdefault(chave, []).append(float(val))
        if esperar_relogio and k < n_leituras - 1:
            restante = t0 + (k + 1) * dt_passo - time.monotonic()
            if restante > 0.0:
                time.sleep(restante)

    filtrado, desvio, extremos = {}, {}, {}
    for chave, vals in historico.items():
        arr = np.asarray(vals, dtype=float)
        fin = arr[np.isfinite(arr)]
        filtrado[chave] = media_aparada(fin, fracao=fracao)
        desvio[chave] = float(np.std(fin, ddof=1)) if len(fin) > 1 else 0.0
        extremos[chave] = (float(np.min(fin)), float(np.max(fin))) if len(fin) > 0 else (np.nan, np.nan)
    return filtrado, desvio, extremos


# =============================================================================================
# PARTE 4: COMUNICACAO COM A PLANTA (SIMULADOR REALISTA E CLIENTE OPC DA / OpenOPC)
# =============================================================================================
class TagsSimulados:
    """
    Simulador realista da bancada de 6 tanques (mesma interface de `TagsOPC`).

    Caracteristicas:
      - SEM vazamentos nos tanques;
      - Bombas boas e bombas quase sem vazao mesmo em 100% (baseado em `CAL_BOMBA` + erro de
        escala e leve nao linearidade real);
      - Ruido extremo nos PTs com picos isolados passando de +30 e caindo abaixo de -50;
      - Acoplamento transitorio de mangueira;
      - Sensores nao usados (TK1, TK2, TK5, TK6) emitindo leituras caoticas.
    """

    def __init__(self, seed=0):
        self.rng = np.random.default_rng(seed)
        self.alpha = (cfg.ALPHA1, cfg.ALPHA2)
        self.k = np.asarray(cfg.SIM_K_REAL, dtype=float)
        self.t = 0.0
        self.cmd = {p: 0.0 for p in BOMBAS}
        self._ultimo_dq = np.zeros(2, dtype=float)
        self._q_ant = np.zeros(2, dtype=float)

        conv = Conversor()
        _, u_max = conv.limites_virtuais()
        u_ini = np.minimum(cfg.U_REF, 0.85 * u_max)
        self.cmd = conv.comando(conv.virtual_para_fisicas(u_ini))

        f_init = {p: self._vazao_real(p) for p in BOMBAS}
        q_init = np.array([f_init["P1"] + f_init["PA"], f_init["P2"] + f_init["PB"]])
        a_init = (
            f_init["P1"] / q_init[0] if q_init[0] > 0 else self.alpha[0],
            f_init["P2"] / q_init[1] if q_init[1] > 0 else self.alpha[1],
        )
        self._q_ant = q_init.copy()

        if cfg.SIM_H0 is None:
            self.h = estacionario(q_init, a_init, self.k)
        else:
            self.h = np.asarray(cfg.SIM_H0, dtype=float).copy()

    def _vazao_real(self, p):
        """
        Calcula a vazao fisica real [cm^3/s] entregue pela bomba `p` dado seu comando [%].
        Usa a curva de `CAL_BOMBA[p]` (respeitando bombas boas e fracas) mais erro de escala
        e leve nao linearidade residual para testar a robustez do controlador.
        """
        cmd_p = float(np.clip(self.cmd[p], cfg.COMANDO_MIN, cfg.COMANDO_MAX))
        qs, cs = cfg.CAL_BOMBA[p]
        q_nominal = float(np.interp(cmd_p, cs, qs))
        q_max_p = max(float(max(qs)), 1e-6)
        frac = np.clip(q_nominal / q_max_p, 0.0, 1.0)
        escala = cfg.SIM_ESCALA_BOMBA.get(p, 1.0)
        return float(escala * q_max_p * (frac ** cfg.SIM_EXPOENTE_BOMBA))

    def ler(self):
        """Retorna uma leitura bruta instantanea dos 6 PTs e 4 FTs com ruido e picos extremos."""
        bruto = {}
        artefato = cfg.SIM_ACOPLAMENTO_MANGUEIRA * float(np.sum(np.abs(self._ultimo_dq)))

        for i, tk in enumerate(TANQUES):
            a, b = cfg.CAL_NIVEL[tk]
            if i in cfg.SIM_SENSORES_QUEBRADOS:
                h_med = -15.0 + self.rng.normal(0.0, 20.0)
            else:
                ruido = self.rng.normal(0.0, cfg.SIM_RUIDO_NIVEL)
                # Picos severos esporadicos (geram leituras > +30 e < -50 de vez em quando)
                if self.rng.random() < cfg.SIM_PROB_PICO:
                    sinal = -1.0 if self.rng.random() < 0.55 else 1.0
                    ruido += sinal * self.rng.uniform(0.6, 1.3) * cfg.SIM_AMPLITUDE_PICO
                h_med = self.h[i] + artefato + ruido
            bruto[tk] = float((h_med - b) / a)

        for p in BOMBAS:
            a, b = cfg.CAL_VAZAO[p]
            q_med = 0.90 * self._vazao_real(p) + self.rng.normal(0.0, cfg.SIM_RUIDO_VAZAO)
            bruto[p] = float((q_med - b) / a)
        return bruto

    def escrever(self, comandos):
        """Atualiza os comandos [%] das bombas fisicas e registra o degrau para vibracao."""
        self.cmd.update({p: float(v) for p, v in comandos.items()})
        f = {p: self._vazao_real(p) for p in BOMBAS}
        q_novo = np.array([f["P1"] + f["PA"], f["P2"] + f["PB"]])
        self._ultimo_dq = q_novo - self._q_ant
        self._q_ant = q_novo

    def avancar(self, dt):
        """Integra as EDOs nao lineares reais (SEM vazamentos) por `dt` segundos."""
        self.t += dt
        f = {p: self._vazao_real(p) for p in BOMBAS}
        q = np.array([f["P1"] + f["PA"], f["P2"] + f["PB"]])
        a = (
            f["P1"] / q[0] if q[0] > 0 else self.alpha[0],
            f["P2"] / q[1] if q[1] > 0 else self.alpha[1],
        )
        sol = solve_ivp(
            lambda t, h: edos_theta(h, q, a, self.k, cfg.D, THETA_NOMINAL),
            (0.0, dt),
            self.h,
            method="LSODA",
            rtol=1e-8,
            atol=1e-10,
        )
        self.h = np.clip(sol.y[:, -1], 1e-4, cfg.D)
        self._ultimo_dq *= np.exp(-dt / 1.0)

    def fechar(self):
        pass


class TagsOPC:
    """
    Cliente OPC DA (OpenOPC) para o Intellution iFIX no Windows Server 2012 R2 (Python 3.8).

    Projetado para NUNCA derrubar o sistema por uma leitura ruim pontual: qualquer tag
    com leitura invalida em um instante retorna `nan` e e descartado pela media aparada.
    """

    def __init__(self):
        import OpenOPC
        import pywintypes
        pywintypes.datetime = pywintypes.TimeType

        self.opc = OpenOPC.client()
        if "::" in cfg.OPC_SERVER:
            self.opc.connect(cfg.OPC_SERVER)
        elif cfg.OPC_HOST:
            self.opc.connect(cfg.OPC_SERVER, cfg.OPC_HOST)
        else:
            self.opc.connect(cfg.OPC_SERVER)

        self.mapa_le = {**cfg.TAGS_NIVEL, **cfg.TAGS_VAZAO}
        self.nomes_le = list(self.mapa_le.keys())
        self.tags_le = [self.mapa_le[k] for k in self.nomes_le]
        self.tags_esc = dict(cfg.TAGS_BOMBA)

    def ler(self):
        """Lê os 10 tags em lote; leituras pontuais invalidas viram `nan` sem parar o laço."""
        leituras = self.opc.read(self.tags_le)
        out = {}
        for nome, (tag, val, qual, ts) in zip(self.nomes_le, leituras):
            if val is None or (qual is not None and "Good" not in str(qual)):
                out[nome] = float("nan")
            else:
                out[nome] = float(val)
        return out

    def escrever(self, comandos):
        """Escreve os 4 comandos [%] nos tags BB-*.F_CV em lote (avisa se falhar, sem travar)."""
        pares = [(self.tags_esc[p], float(v)) for p, v in comandos.items()]
        res = self.opc.write(pares)
        for tag, status in res:
            if str(status) != "Success":
                print("AVISO OPC: falha ao escrever %s: %r (sistema segue operando)" % (tag, status))

    def avancar(self, dt):
        pass

    def fechar(self):
        try:
            self.opc.close()
        except Exception:
            pass


def abrir_planta():
    """Retorna `TagsOPC()` se `cfg.MODO == "opc"`, ou `TagsSimulados()` caso contrario."""
    return TagsOPC() if cfg.MODO == "opc" else TagsSimulados()
