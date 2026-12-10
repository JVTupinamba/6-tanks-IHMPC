"""
Fisica da planta de 6 tanques esfericos e comunicacao OPC DA (OpenOPC / iFIX) — v5 (Planta Real).

Unifica em um unico arquivo:
    1. Configuracao dinamica dos tanques controlados (`TANQUES_CONTROLADOS`), validacao de pares
       singulares e derivacao automatica de `C_SAIDA`, `EKF_MEDIDAS` e `EKF_PARAMETROS`.
    2. Modelo fisico nao linear (EDOs, estado estacionario, alvo generalizado, linearizacao, ZOH, mincond).
    3. Classe `Conversor`: aplica `CAL_NIVEL`, `CAL_VAZAO`, `CAL_BOMBA`, calcula os limites
       reais das bombas virtuais respeitando bombas boas e bombas fracas (quase sem vazao em 100%)
       e fornece diagnostico de gargalo/alcance.
    4. Classe `TagsOPC`: cliente OPC DA (OpenOPC / iFIX) com leitura direta segundo a segundo.
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

import config as cfg

TANQUES = ["TK1", "TK2", "TK3", "TK4", "TK5", "TK6"]
BOMBAS = ["P1", "P2", "PA", "PB"]

# Pares estruturalmente singulares em regime permanente:
# TK5 recebe apenas a saida de TK3, e TK6 recebe apenas a saida de TK4.
PARES_SINGULARES = ({2, 4}, {3, 5})

# Ancestrais na cascata hidraulica (usado para verificar posto de observabilidade do EKF)
ANCESTRAIS_TANQUE = {
    0: {0},
    1: {1},
    2: {0, 2},
    3: {1, 3},
    4: {0, 2, 4},
    5: {1, 3, 5},
}


def _normalizar_tanque(item):
    """Converte nome ('TK3') ou indice (2) em indice 0..5 validado."""
    if isinstance(item, str):
        nome = item.strip().upper()
        if nome not in TANQUES:
            raise ValueError("Tanque invalido: %r. Use um de %s." % (item, TANQUES))
        return TANQUES.index(nome)
    idx = int(item)
    if 0 <= idx < 6:
        return idx
    raise ValueError("Indice de tanque invalido: %r (use 0..5 ou 'TK1'..'TK6')." % (item,))


def indices_controlados(tanques=None):
    """Retorna os 2 indices (0..5) dos tanques controlados, bloqueando pares singulares."""
    lista = cfg.TANQUES_CONTROLADOS if tanques is None else tanques
    idxs = [_normalizar_tanque(x) for x in lista]
    if len(idxs) != 2 or idxs[0] == idxs[1]:
        raise ValueError("TANQUES_CONTROLADOS deve conter exatamente 2 tanques distintos.")
    if set(idxs) in PARES_SINGULARES:
        raise ValueError(
            "Par %s singular em regime permanente (o tanque inferior recebe apenas a saida do superior)."
            % ([TANQUES[i] for i in idxs],)
        )
    return idxs


def nomes_controlados(tanques=None):
    """Retorna os 2 nomes ['TKx', 'TKy'] dos tanques controlados."""
    return [TANQUES[i] for i in indices_controlados(tanques)]


def matriz_saida(idx_ctrl=None):
    """Constroi a matriz de saida C (2x6) para o par de tanques controlados."""
    idxs = indices_controlados() if idx_ctrl is None else list(idx_ctrl)
    C = np.zeros((2, 6), dtype=float)
    C[0, idxs[0]] = 1.0
    C[1, idxs[1]] = 1.0
    return C


def medidas_ekf():
    """Retorna os indices de tanques medidos pelo EKF (padrao: `TANQUES_CONTROLADOS`)."""
    if cfg.EKF_MEDIDAS is None:
        return indices_controlados()
    return [_normalizar_tanque(x) for x in cfg.EKF_MEDIDAS]


def parametros_ekf():
    """Retorna os nomes dos parametros estimados pelo EKF (padrao: ['d<A>', 'd<B>'])."""
    if cfg.EKF_PARAMETROS is None:
        return ["d%d" % (i + 1) for i in indices_controlados()]
    return list(cfg.EKF_PARAMETROS)


def sensores_aviso_alto():
    """Retorna os indices dos tanques vigiados para print de nivel alto."""
    if cfg.SENSORES_AVISO_ALTO is None:
        return indices_controlados()
    return [_normalizar_tanque(x) for x in cfg.SENSORES_AVISO_ALTO]


# Matriz de saida C padrao baseada em `cfg.TANQUES_CONTROLADOS`
C_SAIDA = matriz_saida()

# Vetor completo de parametros auxiliares do modelo (14 posicoes):
#   0..5  : f_k1..f_k6 (mantidos fixos em 1.0 -> nao estimamos constantes das valvulas)
#   6..7  : f_b1, f_b2 (mantidos fixos em 1.0 por padrao)
#   8..13 : d1..d6     (integradores de offset em cm^3/s para erro estacionario zero)
NOMES_THETA = [
    "f_k1", "f_k2", "f_k3", "f_k4", "f_k5", "f_k6",
    "f_b1", "f_b2",
    "d1", "d2", "d3", "d4", "d5", "d6",
]
THETA_NOMINAL = np.array([1.0] * 8 + [0.0] * 6, dtype=float)


# =============================================================================================
# PARTE 1: MODELO FISICO DOS 6 TANQUES ESFERICOS E CONTAS LINEARES DO IHMPC
# =============================================================================================
def edos_theta(h, q, alpha, k, D, theta):
    """
    Calcula as derivadas temporais dh/dt [cm/s] dos 6 tanques esfericos.

    Balanco de massa por esfera i:
        A(h_i) * dh_i/dt = q_entra_i - f_ki * k_i * sqrt(h_i) - d_i
    onde A(h_i) = pi * h_i * (D - h_i) e a area circular na altura h_i, e d_1..d_6 sao
    os termos integradores de offset do EKF (zeros na planta fisica nominal).
    """
    a1, a2 = alpha
    fk = theta[:6]
    fb1, fb2 = theta[6], theta[7]
    d = theta[8:14]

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

    return (qin - (qout + d)) / A


def estacionario_theta(q, alpha, k, theta):
    """Calcula o estado estacionario h_ee [cm] para vazoes virtuais constantes q."""
    a1, a2 = alpha
    fk = theta[:6]
    fb1, fb2 = theta[6], theta[7]
    d = theta[8:14]

    Q1 = max(a1 * fb1 * q[0] - d[0], 0.0)
    Q2 = max(a2 * fb2 * q[1] - d[1], 0.0)
    Q3 = max(Q1 + (1.0 - a2) * fb2 * q[1] - d[2], 0.0)
    Q4 = max(Q2 + (1.0 - a1) * fb1 * q[0] - d[3], 0.0)
    Q5 = max(Q3 - d[4], 0.0)
    Q6 = max(Q4 - d[5], 0.0)
    Q = np.array([Q1, Q2, Q3, Q4, Q5, Q6], dtype=float)
    return (Q / (fk * k)) ** 2


def estacionario(q, alpha, k):
    """Atalho para o estado estacionario nominal (todos os parametros em THETA_NOMINAL)."""
    return estacionario_theta(q, alpha, k, THETA_NOMINAL)


def alvo_theta(sp, alpha, k, theta, u_lo, u_hi, idx_ctrl=None):
    """
    Calcula o ponto de equilibrio alvo (x_s, u_s) para levar o par controlado ao set-point `sp`.

    Respeita os limites reais [u_lo, u_hi] impostos pelas bombas fisicas (incluindo bombas
    fracas!). Se o set-point exigir mais vazao do que alguma bomba consegue entregar em 100%,
    projeta automaticamente no equilibrio alcancavel mais proximo dentro de [u_lo, u_hi].
    """
    idxs = indices_controlados() if idx_ctrl is None else list(idx_ctrl)
    C_mat = matriz_saida(idxs)
    a1, a2 = alpha
    fk = theta[:6]
    fb1, fb2 = theta[6], theta[7]
    d = theta[8:14]
    sp_arr = np.asarray(sp, dtype=float)

    M_all = np.array([
        [a1 * fb1, 0.0],
        [0.0, a2 * fb2],
        [a1 * fb1, (1.0 - a2) * fb2],
        [(1.0 - a1) * fb1, a2 * fb2],
        [a1 * fb1, (1.0 - a2) * fb2],
        [(1.0 - a1) * fb1, a2 * fb2],
    ], dtype=float)
    D_cum = np.array([
        d[0],
        d[1],
        d[0] + d[2],
        d[1] + d[3],
        d[0] + d[2] + d[4],
        d[1] + d[3] + d[5],
    ], dtype=float)

    M = M_all[idxs, :]
    rhs = np.array([
        fk[idxs[0]] * k[idxs[0]] * np.sqrt(max(float(sp_arr[0]), 1e-4)) + D_cum[idxs[0]],
        fk[idxs[1]] * k[idxs[1]] * np.sqrt(max(float(sp_arr[1]), 1e-4)) + D_cum[idxs[1]],
    ], dtype=float)

    try:
        u_s = np.linalg.solve(M, rhs)
        if np.all(u_s >= u_lo) and np.all(u_s <= u_hi):
            x_s = estacionario_theta(u_s, alpha, k, theta)
            if np.allclose(C_mat @ x_s, sp_arr, atol=1e-3):
                return x_s, u_s, True
        u_chute = np.clip(u_s, u_lo, u_hi)
    except np.linalg.LinAlgError:
        u_chute = 0.5 * (np.asarray(u_lo, dtype=float) + np.asarray(u_hi, dtype=float))

    # Set-point fora do envelope real das bombas -> encontra o melhor alvo viavel
    def erro(q_cand):
        y_cand = C_mat @ estacionario_theta(q_cand, alpha, k, theta)
        return float(np.sum((y_cand - sp_arr) ** 2))

    res = minimize(
        erro,
        u_chute,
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
        """Calcula os alfas efetivos medidos pelos FTs (diagnostico no log e grafico)."""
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
        e calcula os niveis estacionarios nominais maximos alcancaveis em todos os tanques.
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
# PARTE 3: CLIENTE OPC DA (OpenOPC / Intellution iFIX) PARA A PLANTA REAL
# =============================================================================================
class TagsOPC:
    """
    Cliente OPC DA (OpenOPC) para o Intellution iFIX no Windows Server 2012 R2 (Python 3.8).

    Faz 1 leitura direta dos 10 tags por ciclo (`TS = 1.0` s). Se algum tag vier invalido
    em um segundo especifico, retorna `nan` naquele canal para o EKF seguir pela previsao.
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
        """Le os 10 tags em lote; leituras pontuais invalidas viram `nan` sem parar o laco."""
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

    def fechar(self):
        try:
            self.opc.close()
        except Exception:
            pass


def abrir_planta():
    """Abre a conexao OPC DA com a planta real."""
    return TagsOPC()
