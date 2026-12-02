"""
Entrada e saída da planta: leitura de níveis e vazões, escrita do comando das 4 bombas.

Duas implementações com a mesma interface (ler / escrever / avancar):
  - TagsSimulados: planta não linear no próprio Python, com válvulas, sensores e bombas diferentes do modelo;
  - TagsOPC: servidor OPC UA da planta real (biblioteca asyncua, interface síncrona).

A conversão entre sinais brutos e unidades de engenharia, e entre as 2 bombas virtuais (com alpha)
e as 4 bombas físicas, fica na classe Conversor, comum aos dois casos.
"""
import numpy as np
from scipy.integrate import solve_ivp

import config as cfg
from modelo import edos_theta, estacionario, THETA_NOMINAL

TANQUES = ["TK1", "TK2", "TK3", "TK4", "TK5", "TK6"]
BOMBAS = ["P1", "P2", "PA", "PB"]


# =============================================================================================
class Conversor:
    """Calibrações e mapeamento bombas virtuais (q1, q2) <-> bombas físicas (P1, P2, PA, PB)."""

    def __init__(self, alpha1=cfg.ALPHA1, alpha2=cfg.ALPHA2):
        self.a1, self.a2 = alpha1, alpha2

    # ---- níveis e vazões medidos -------------------------------------------------------------
    def niveis_cm(self, bruto):
        return np.array([cfg.CAL_NIVEL[tk][0] * bruto[tk] + cfg.CAL_NIVEL[tk][1] for tk in TANQUES])

    def vazoes_cm3s(self, bruto):
        return {p: cfg.CAL_VAZAO[p][0] * bruto[p] + cfg.CAL_VAZAO[p][1] for p in BOMBAS}

    def q_virtual_medido(self, vazoes):
        """Vazão total de cada bomba virtual a partir das 4 vazões físicas medidas."""
        return np.array([vazoes["P1"] + vazoes["PA"], vazoes["P2"] + vazoes["PB"]])

    def alpha_medido(self, vazoes):
        q = self.q_virtual_medido(vazoes)
        return np.array([vazoes["P1"] / q[0] if q[0] > 1 else np.nan,
                         vazoes["P2"] / q[1] if q[1] > 1 else np.nan])

    # ---- comando ---------------------------------------------------------------------------
    def virtual_para_fisicas(self, q):
        """(q1, q2) -> vazões desejadas das 4 bombas físicas."""
        return {"P1": self.a1 * q[0], "PA": (1 - self.a1) * q[0],
                "P2": self.a2 * q[1], "PB": (1 - self.a2) * q[1]}

    def comando(self, vazoes_fisicas):
        """Vazão desejada de cada bomba física -> valor a escrever no tag (curva da bomba)."""
        out = {}
        for p, qf in vazoes_fisicas.items():
            qs, cs = cfg.CAL_BOMBA[p]
            out[p] = float(np.clip(np.interp(qf, qs, cs), cfg.COMANDO_MIN, cfg.COMANDO_MAX))
        return out

    def limites_virtuais(self):
        """Faixa de q1 e q2 compatível com 0 <= vazão de cada bomba física <= Q_BOMBA_MAX_UTIL."""
        qmax1 = cfg.Q_BOMBA_MAX_UTIL / max(self.a1, 1 - self.a1)
        qmax2 = cfg.Q_BOMBA_MAX_UTIL / max(self.a2, 1 - self.a2)
        return np.array([0.0, 0.0]), np.array([qmax1, qmax2])


# =============================================================================================
class TagsSimulados:
    """Planta simulada, com a mesma interface de TagsOPC. Os sinais brutos passam pelas calibrações inversas."""

    def __init__(self, seed=0):
        self.rng = np.random.default_rng(seed)
        self.alpha = (cfg.ALPHA1, cfg.ALPHA2)
        self.k = cfg.SIM_K_REAL
        self.t = 0.0
        self.cmd = {p: 0.0 for p in BOMBAS}
        conv = Conversor()
        if cfg.SIM_H0 is None:
            self.h = estacionario(cfg.U_REF, self.alpha, self.k)
        else:
            self.h = np.array(cfg.SIM_H0, float)
        # começa com as bombas no comando correspondente a U_REF
        self.cmd = conv.comando(conv.virtual_para_fisicas(cfg.U_REF))

    def _vazao_real(self, p):
        return cfg.Q_BOMBA_MAX * (np.clip(self.cmd[p], 0, 100) / 100.0) ** cfg.SIM_EXPOENTE_BOMBA

    def ler(self):
        bruto = {}
        for i, tk in enumerate(TANQUES):
            a, b = cfg.CAL_NIVEL[tk]
            bruto[tk] = (self.h[i] + self.rng.normal(0, cfg.SIM_RUIDO_NIVEL) - b) / a
        for p in BOMBAS:
            a, b = cfg.CAL_VAZAO[p]
            bruto[p] = (self._vazao_real(p) + self.rng.normal(0, cfg.SIM_RUIDO_VAZAO) - b) / a
        return bruto

    def escrever(self, comandos):
        self.cmd.update(comandos)

    def avancar(self, dt):
        self.t += dt
        vaz = 0.0
        for t0, v in cfg.SIM_VAZAMENTO_TK4:
            if self.t >= t0:
                vaz = v
        f = {p: self._vazao_real(p) for p in BOMBAS}
        # a planta simulada recebe as vazões físicas; converte para (q1, q2, alpha) equivalentes
        q = np.array([f["P1"] + f["PA"], f["P2"] + f["PB"]])
        a = (f["P1"] / q[0] if q[0] > 0 else self.alpha[0], f["P2"] / q[1] if q[1] > 0 else self.alpha[1])
        th = THETA_NOMINAL.copy(); th[9] = vaz                  # vazamento não medido no TK4
        sol = solve_ivp(lambda t, h: edos_theta(h, q, a, self.k, cfg.D, th), (0, dt), self.h,
                        method="LSODA", rtol=1e-8, atol=1e-10)
        self.h = np.clip(sol.y[:, -1], 1e-4, cfg.D)    # tanque não fica negativo; acima de D transborda

    def fechar(self):
        pass


# =============================================================================================
class TagsOPC:
    """Cliente OPC UA (asyncua.sync). Lê os 10 sinais e escreve os 4 comandos pelos NodeIds de config.py."""

    def __init__(self):
        from asyncua.sync import Client
        from asyncua import ua
        self.ua = ua
        self.cli = Client(cfg.OPC_URL, timeout=cfg.OPC_TIMEOUT)
        if cfg.OPC_USUARIO:
            self.cli.set_user(cfg.OPC_USUARIO)
            self.cli.set_password(cfg.OPC_SENHA)
        self.cli.connect()
        self.nodes_le = {**{tk: self.cli.get_node(n) for tk, n in cfg.NODES_NIVEL.items()},
                         **{p: self.cli.get_node(n) for p, n in cfg.NODES_VAZAO.items()}}
        self.nodes_esc = {p: self.cli.get_node(n) for p, n in cfg.NODES_BOMBA.items()}
        self.vtipo = getattr(ua.VariantType, cfg.TIPO_COMANDO_OPC)

    def ler(self):
        nomes = list(self.nodes_le)
        valores = self.cli.read_values([self.nodes_le[n] for n in nomes])
        return {n: float(v) for n, v in zip(nomes, valores)}

    def escrever(self, comandos):
        for p, v in comandos.items():
            val = int(round(v)) if "Int" in cfg.TIPO_COMANDO_OPC else float(v)
            self.nodes_esc[p].write_value(self.ua.Variant(val, self.vtipo))

    def avancar(self, dt):
        pass                     # a planta real avança sozinha; o laço principal espera Ts

    def fechar(self):
        try:
            self.cli.disconnect()
        except Exception:
            pass


def abrir_planta():
    return TagsOPC() if cfg.MODO == "opc" else TagsSimulados()
