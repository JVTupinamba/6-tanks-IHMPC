"""
Caixa de ferramentas unica de laboratorio (KISS) para a planta real via OPC DA (v5 — 1 Hz).

Subcomandos disponiveis:
  1. python ferramentas.py listar_opc [--servidores | --raiz RAIZ]
        Lista servidores OPC DA disponiveis ou navega pelas tags do iFIX (so leitura).

  2. python ferramentas.py teste_opc [BOMBA CMD]
        Mede latencia OPC, verifica qualidade de todos os tags e (opcional) testa escrita
        + readback em uma bomba (ex.: `python ferramentas.py teste_opc P1 20`).

  3. python ferramentas.py checar_bombas
        Analisa `CAL_BOMBA`, `ALPHA1`, `ALPHA2` e `TANQUES_CONTROLADOS` no `config.py`:
        mostra a vazao maxima de cada bomba fisica, aponta o gargalo de q1 e q2 e informa
        os niveis maximos nominais alcancaveis nos tanques controlados (e nos demais).

  4. python ferramentas.py monitor
        Exibe leituras calibradas de segundo em segundo (1 Hz), vazoes e razoes efetivas
        (alpha1, alpha2) em tempo real (Ctrl+C para sair).

  5. python ferramentas.py mapear BOMBA [CMD] [DURACAO_S]
        Aciona UMA bomba por vez olhando de segundo em segundo e mostra qual FT e qual PT
        reagiram mais.

  6. python ferramentas.py cal_nivel TK [DURACAO_S]
        Calibracao em 2 pontos na regua coletando 1 leitura por segundo (`DURACAO_S` = numero
        de segundos/amostras em cada ponto, ex.: 60 = 60 s no nivel 1 e 60 s no nivel 2).
        Calcula (a, b) e EKF_R.

  7. python ferramentas.py curva_bomba BOMBA c1 c2 c3 ...
        Levanta a tabela % -> cm^3/s olhando de segundo em segundo, removendo zona morta
        repetida e garantindo monotonicidade para `CAL_BOMBA`.

  8. python ferramentas.py plotar [arquivo.csv] [--sem-janela]
        Gera graficos completos do log salvo por `controle.py` (5 linhas x 2 colunas,
        incluindo os plots de alpha1 e alpha2 medidos vs nominais).

Ctrl+C em qualquer comando que aciona bombas zera todas as 4 bombas imediatamente.
"""
import sys
import time
import numpy as np

import config as cfg
from planta import (
    BOMBAS,
    Conversor,
    TANQUES,
    abrir_planta,
    indices_controlados,
    nomes_controlados,
)

POSICAO_TANQUE = {1: "topo", 2: "topo", 3: "meio", 4: "meio", 5: "base", 6: "base"}


# =============================================================================================
# AUXILIAR OPC DA DIRETO (PARA LISTAGEM E TESTE DE LATENCIA/READBACK)
# =============================================================================================
def conectar_opc_direto():
    """Abre um cliente OpenOPC bruto (usado nos diagnosticos de baixo nivel)."""
    import OpenOPC
    import pywintypes
    pywintypes.datetime = pywintypes.TimeType

    opc = OpenOPC.client()
    if "::" in cfg.OPC_SERVER:
        opc.connect(cfg.OPC_SERVER)
    elif cfg.OPC_HOST:
        opc.connect(cfg.OPC_SERVER, cfg.OPC_HOST)
    else:
        opc.connect(cfg.OPC_SERVER)
    return opc


def zerar_bombas_opc(opc):
    """Envia `cfg.COMANDO_MIN` para as 4 bombas fisicas em uma unica escrita em lote."""
    pares = [(cfg.TAGS_BOMBA[p], float(cfg.COMANDO_MIN)) for p in BOMBAS]
    opc.write(pares)


# =============================================================================================
# 1. LISTAR SERVIDORES / TAGS OPC DA (SO LEITURA)
# =============================================================================================
def cmd_listar_opc(args):
    """Lista servidores OPC DA na rede ou busca tags sob uma raiz no iFIX."""
    import OpenOPC
    import pywintypes
    pywintypes.datetime = pywintypes.TimeType

    opc = OpenOPC.client()
    if "--servidores" in args:
        host = cfg.OPC_HOST if cfg.OPC_HOST else "localhost"
        print("Servidores OPC DA em %s:" % host)
        for srv in opc.servers(host):
            print("  -", srv)
        return

    raiz = cfg.PREFIXO + ".*"
    if "--raiz" in args:
        idx = args.index("--raiz")
        if idx + 1 < len(args):
            raiz = args[idx + 1]

    opc = conectar_opc_direto()
    try:
        print("Listando tags com filtro: %s" % raiz)
        tags = opc.list(raiz, flat=True)
        for tag in tags:
            print("  ", tag)
        print("Total encontrado: %d" % len(tags))
    finally:
        opc.close()


# =============================================================================================
# 2. TESTE DE CONEXAO, LATENCIA, QUALIDADE E READBACK NO iFIX
# =============================================================================================
def cmd_teste_opc(bomba=None, valor=None):
    """
    Mede latencia de leitura OPC em 10 ciclos, checa qualidade de todos os tags e,
    se `bomba` e `valor` forem passados, escreve o comando e confirma readback apos 3 s.
    """
    opc = conectar_opc_direto()
    todas = {**cfg.TAGS_NIVEL, **cfg.TAGS_VAZAO, **cfg.TAGS_BOMBA}
    nomes = list(todas.keys())
    enderecos = [todas[k] for k in nomes]

    try:
        print("=== 1. Teste de leitura e latencia (10 ciclos) ===")
        tempos_ms = []
        ultima = None
        for _ in range(10):
            t0 = time.perf_counter()
            ultima = opc.read(enderecos)
            tempos_ms.append((time.perf_counter() - t0) * 1e3)
            time.sleep(0.15)

        print("Latencia: media = %.1f ms | max = %.1f ms" % (np.mean(tempos_ms), np.max(tempos_ms)))
        if np.max(tempos_ms) > 500.0:
            print("ATENCAO: OPC lento (> 500 ms) -> verifique a rede antes de rodar em TS = 1.0 s")

        print("\nLeitura bruta atual e qualidade:")
        for nome, (tag, val, qual, ts) in zip(nomes, ultima):
            ok = (val is not None) and ("Good" in str(qual))
            print("  %-4s (%-32s) = %-12r | qual=%-10s [%s]"
                  % (nome, tag, val, qual, "OK" if ok else "ERRO"))

        if bomba is not None and valor is not None:
            if bomba not in BOMBAS:
                raise ValueError("Bomba invalida. Use uma de: %s" % BOMBAS)
            tag_b = cfg.TAGS_BOMBA[bomba]
            print("\n=== 2. Teste de escrita + readback em %s (%s) ===" % (bomba, tag_b))
            res = opc.write((tag_b, float(valor)))
            print("Escrito %.2f -> retorno=%r. Aguardando 3 s..." % (valor, res))
            time.sleep(3.0)
            val_lido, qual_lido, _ = opc.read(tag_b)
            print("Lido de volta: %r (qual=%s)" % (val_lido, qual_lido))
            if val_lido is None or abs(float(val_lido) - float(valor)) > 0.5:
                print("ALERTA: valor NAO se manteve! Confira modo REMOTO/MANUAL no iFIX.")
            else:
                print("SUCESSO: o iFIX aceitou e manteve o comando.")
            opc.write((tag_b, float(cfg.COMANDO_MIN)))
    finally:
        if bomba is not None:
            try:
                zerar_bombas_opc(opc)
            except Exception as exc:
                print("!!! FALHA AO ZERAR BOMBAS (%s) -> DESLIGUE NO PAINEL !!!" % exc)
        opc.close()


# =============================================================================================
# 3. DIAGNOSTICO DE CAPACIDADE DAS BOMBAS (BOMBAS BOAS vs BOMBAS FRACAS)
# =============================================================================================
def cmd_checar_bombas():
    """
    Mostra o envelope real de operacao dado pelas curvas `CAL_BOMBA` e por `(ALPHA1, ALPHA2)`.
    Util para verificar o impacto de bombas quase sem vazao mesmo em 100%.
    """
    idx_ctrl = indices_controlados()
    tks_ctrl = nomes_controlados()
    conv = Conversor()
    diag = conv.diagnostico_bombas()
    qm = diag["q_max_fisicas"]
    u_max = diag["u_max"]
    h_max = diag["h_max_nominal"]

    print("=== Diagnostico de Capacidade das Bombas (CAL_BOMBA) ===")
    print("Tanques controlados: %s" % tks_ctrl)
    print("Divisao virtual atual: ALPHA1 = %.2f (P1->TK1, PA->TK4) | ALPHA2 = %.2f (P2->TK2, PB->TK3)"
          % (cfg.ALPHA1, cfg.ALPHA2))
    print("\nVazao maxima fisica em 100%% (cadastrada em CAL_BOMBA):")
    for p in BOMBAS:
        print("  %-3s : %6.1f cm3/s" % (p, qm[p]))

    print("\nLimites das bombas virtuais:")
    print("  q1_max = %6.1f cm3/s  (gargalo: %s)" % (u_max[0], diag["gargalo_q1"]))
    print("  q2_max = %6.1f cm3/s  (gargalo: %s)" % (u_max[1], diag["gargalo_q2"]))

    print("\nNiveis estacionarios nominais maximos alcancaveis (K_VALV=%.1f):" % float(cfg.K_VALV[0]))
    for i, tk in enumerate(TANQUES):
        marca = "  <-- CONTROLADO" if i in idx_ctrl else ""
        print("  %s (h%d_max) = %5.1f cm%s" % (tk, i + 1, h_max[i], marca))

    print("\nDica: mantenha os set-points em SP_PROGRAMA abaixo dos maximos de %s." % tks_ctrl)
    print("Se uma bomba estiver limitando demais um canal, reduza o ALPHA correspondente a ela")
    print("(mantendo ALPHA1 + ALPHA2 <= 0.80 para preservar fase minima).")


# =============================================================================================
# 4. MONITOR EM TEMPO REAL (SO LEITURA, DE SEGUNDO EM SEGUNDO)
# =============================================================================================
def cmd_monitor():
    """Mostra continuamente as leituras calibradas de segundo em segundo (1 Hz)."""
    idx_ctrl = indices_controlados()
    i_a, i_b = idx_ctrl
    tk_a, tk_b = nomes_controlados()
    conv = Conversor()
    planta = abrir_planta()
    print("Monitor ativo para %s (1 leitura por segundo, SEM clip). Ctrl+C para sair." % [tk_a, tk_b])
    t0 = time.monotonic()
    k = 0
    try:
        while True:
            bruto = planta.ler()
            h = conv.niveis_cm(bruto)
            v = conv.vazoes_cm3s(bruto)
            a_med = conv.alpha_medido(v)
            print(
                "%s | %s=%6.2f cm | %s=%6.2f cm | a=(%.2f,%.2f) | F=%s"
                % (time.strftime("%H:%M:%S"),
                   tk_a, h[i_a],
                   tk_b, h[i_b],
                   a_med[0], a_med[1],
                   {p: round(v[p], 1) for p in BOMBAS})
            )
            k += 1
            espera = t0 + k * 1.0 - time.monotonic()
            if espera > 0.0:
                time.sleep(espera)
    finally:
        planta.fechar()


# =============================================================================================
# 5. MAPEAMENTO FISICO (CONFIRMA QUAL BOMBA VAI PARA QUAL FT E QUAL PT, DE 1 EM 1 s)
# =============================================================================================
def cmd_mapear(bomba, comando=30.0, duracao=15.0):
    """Aciona apenas `bomba` por `duracao` s (1 leitura/s) e ranqueia quais FTs e PTs mais variaram."""
    if bomba not in BOMBAS:
        raise ValueError("Bomba invalida. Use uma de: %s" % BOMBAS)
    planta = abrir_planta()
    try:
        planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        print("Lendo linha de base (3 s, 1 leitura/s)...")
        leituras_base = []
        t_base = time.monotonic()
        for s in range(3):
            leituras_base.append(planta.ler())
            if s < 2:
                restante = t_base + (s + 1) * 1.0 - time.monotonic()
                if restante > 0.0:
                    time.sleep(restante)
        n0 = np.nanmean([[b[tk] for tk in TANQUES] for b in leituras_base], axis=0)
        v0 = np.nanmean([[b[p] for p in BOMBAS] for b in leituras_base], axis=0)

        print("Acionando APENAS %s = %.1f%% por %.0f s..." % (bomba, comando, duracao))
        cmd = {p: cfg.COMANDO_MIN for p in BOMBAS}
        cmd[bomba] = float(comando)
        planta.escrever(cmd)

        max_dn = np.zeros(len(TANQUES))
        max_dv = np.zeros(len(BOMBAS))
        t0 = time.monotonic()
        for seg in range(1, int(duracao) + 1):
            restante = t0 + seg * 1.0 - time.monotonic()
            if restante > 0.0:
                time.sleep(restante)
            b = planta.ler()
            dn = np.array([b[tk] for tk in TANQUES]) - n0
            dv = np.array([b[p] for p in BOMBAS]) - v0
            max_dn = np.where(np.isfinite(dn) & (np.abs(dn) > np.abs(max_dn)), dn, max_dn)
            max_dv = np.where(np.isfinite(dv) & (np.abs(dv) > np.abs(max_dv)), dv, max_dv)
            print("t=%2ds | dFT=%s | dPT=%s" % (seg, np.round(dv, 2).tolist(), np.round(dn, 2).tolist()))

        planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        ordem_ft = sorted(zip(BOMBAS, max_dv), key=lambda x: -abs(x[1]))
        ordem_pt = sorted(zip(TANQUES, max_dn), key=lambda x: -x[1])
        print("\nFTs que mais variaram:", [(k, round(float(v), 2)) for k, v in ordem_ft])
        print("PTs que mais subiram :", [(k, round(float(v), 2)) for k, v in ordem_pt])
        print("Convencao esperada: P1->TK1, P2->TK2, PA->TK4, PB->TK3.")
    finally:
        try:
            planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        except Exception as exc:
            print("!!! FALHA AO ZERAR BOMBAS (%s) -> DESLIGUE NO PAINEL !!!" % exc)
        planta.fechar()


# =============================================================================================
# 6. CALIBRACAO DE NIVEL (2 PONTOS NA REGUA, 1 LEITURA POR SEGUNDO)
# =============================================================================================
def coletar_ponto_1hz(planta, tk, duracao_s=60.0):
    """
    Coleta 1 amostra bruta por segundo ao longo de `duracao_s` segundos (`dt = 1.0` s)
    e retorna mediana (imune a picos extremos isolados) e desvio-padrao de 1 leitura.
    """
    n_amostras = max(5, int(round(duracao_s)))
    vals = []
    t0 = time.monotonic()
    for k in range(n_amostras):
        vals.append(float(planta.ler()[tk]))
        if k < n_amostras - 1:
            restante = t0 + (k + 1) * 1.0 - time.monotonic()
            if restante > 0.0:
                time.sleep(restante)
    arr = np.asarray(vals, dtype=float)
    fin = arr[np.isfinite(arr)]
    centro = float(np.median(fin))
    std = float(np.std(fin, ddof=1)) if len(fin) > 1 else 0.0
    erro_padrao = std / np.sqrt(max(1, len(fin)))
    return centro, std, erro_padrao, len(fin), float(np.min(fin)), float(np.max(fin))


def cmd_cal_nivel(tk, duracao_s=60.0):
    """
    Calibra a reta linear h [cm] = a * bruto + b de um tanque usando 2 alturas na regua,
    coletando 1 leitura por segundo durante `duracao_s` segundos em cada ponto.
    """
    if tk not in TANQUES:
        raise ValueError("Tanque invalido. Use um de: %s" % TANQUES)
    planta = abrir_planta()
    try:
        print("=== Calibracao de %s (%.0f s em cada ponto, 1 leitura/s) ===" % (tk, duracao_s))
        print("DICA: faca a calibracao com agua circulando na faixa de operacao (ex.: ~8 cm e ~18 cm).")

        input("\n1) Estabilize %s no NIVEL 1 (ex.: ~7 a 9 cm na regua) e aperte Enter..." % tk)
        print("   Coletando 1 leitura/s durante %.0f s..." % duracao_s)
        x1, s1, se1, n1, min1, max1 = coletar_ponto_1hz(planta, tk, duracao_s=duracao_s)
        print("   Ponto 1 (%d amostras): mediana=%.4f | min=%.1f, max=%.1f | std=%.2f | erro=+-%.2f"
              % (n1, x1, min1, max1, s1, se1))
        h1 = float(input("   Digite a altura medida na REGUA [cm] para o nivel 1: ").replace(",", "."))

        input("\n2) Leve %s ao NIVEL 2 (ex.: ~16 a 19 cm na regua) e aperte Enter..." % tk)
        print("   Coletando 1 leitura/s durante %.0f s..." % duracao_s)
        x2, s2, se2, n2, min2, max2 = coletar_ponto_1hz(planta, tk, duracao_s=duracao_s)
        print("   Ponto 2 (%d amostras): mediana=%.4f | min=%.1f, max=%.1f | std=%.2f | erro=+-%.2f"
              % (n2, x2, min2, max2, s2, se2))
        h2 = float(input("   Digite a altura medida na REGUA [cm] para o nivel 2: ").replace(",", "."))

        if abs(x2 - x1) < 1e-6:
            raise RuntimeError("Valores iguais (%.4f e %.4f); sensor travado!" % (x1, x2))

        a = (h2 - h1) / (x2 - x1)
        b = h1 - a * x1

        sigma_bruto = 0.5 * (s1 + s2)
        sigma_cm_1 = abs(a) * sigma_bruto
        snr_cal = abs(x2 - x1) / max(np.hypot(se1, se2), 1e-9)

        print("\n=== Resultado da calibracao de %s ===" % tk)
        print("Separacao entre pontos = %.3f bruto | Incerteza combinada = %.3f (razao = %.1fx)"
              % (abs(x2 - x1), np.hypot(se1, se2), snr_cal))
        if snr_cal < 5.0:
            print("AVISO: ruido muito alto em relacao a variacao do sinal! Considere repetir com 90 s.")
        print("Ruido convertido (1 leitura/s): +-%.2f cm (1 sigma)" % sigma_cm_1)
        print("\nCole no config.py:")
        print('CAL_NIVEL["%s"] = (%.6f, %.6f)' % (tk, a, b))
        print("EKF_R = %.2f ** 2   # baseado no ruido medido de 1 leitura/s" % max(0.5, round(sigma_cm_1, 2)))
    finally:
        planta.fechar()


# =============================================================================================
# 7. CURVA DA BOMBA (% -> cm^3/s) SEM ZONA MORTA REPETIDA (1 LEITURA/s)
# =============================================================================================
def cmd_curva_bomba(bomba, comandos, t_patamar=20.0, limiar_zero=1.5):
    """
    Levanta a tabela `CAL_BOMBA[bomba]` ligando a bomba em cada comando [%] listado,
    lendo a vazao de segundo em segundo durante `t_patamar` segundos.
    """
    if bomba not in BOMBAS:
        raise ValueError("Bomba invalida. Use uma de: %s" % BOMBAS)
    conv = Conversor()
    planta = abrir_planta()
    pts_brutos = []
    try:
        for c in sorted(comandos):
            cmd = {p: cfg.COMANDO_MIN for p in BOMBAS}
            cmd[bomba] = float(c)
            planta.escrever(cmd)

            leituras = []
            n_passos = max(4, int(round(t_patamar)))
            t0 = time.monotonic()
            for k in range(n_passos):
                restante = t0 + (k + 1) * 1.0 - time.monotonic()
                if restante > 0.0:
                    time.sleep(restante)
                b = planta.ler()
                leituras.append(conv.vazoes_cm3s(b)[bomba])

            arr = np.asarray(leituras[len(leituras) // 2:], dtype=float)
            fin = arr[np.isfinite(arr)]
            q_med = float(np.mean(fin)) if len(fin) else 0.0
            pts_brutos.append((q_med, float(c)))
            print("%s: comando %6.1f%% -> vazao %7.2f cm3/s" % (bomba, c, q_med))

        qs_limpos, cs_limpos = [0.0], [float(cfg.COMANDO_MIN)]
        for q_med, c in sorted(pts_brutos, key=lambda x: x[1]):
            if q_med <= limiar_zero:
                continue
            if q_med <= qs_limpos[-1] + 0.5:
                print("AVISO: ponto (q=%.2f, cmd=%.1f) ignorado por nao ser crescente." % (q_med, c))
                continue
            qs_limpos.append(round(q_med, 2))
            cs_limpos.append(round(c, 2))

        print("\nTabela limpa (cole no config.py):")
        print('CAL_BOMBA["%s"] = (%s, %s)' % (bomba, qs_limpos, cs_limpos))
    finally:
        try:
            planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        except Exception as exc:
            print("!!! FALHA AO ZERAR BOMBAS (%s) -> DESLIGUE NO PAINEL !!!" % exc)
        planta.fechar()


# =============================================================================================
# 8. GRAFICOS DO LOG DO CONTROLE (5x2: NIVEIS, NAO CONTROLADOS, VAZOES/CMD, INTEGRADORES, ALFAS)
# =============================================================================================
def cmd_plotar(arq=None, salvar_apenas=False):
    """
    Plota:
      - Linha 1: Tanques controlados (leitura 1 Hz, EKF e set-points);
      - Linha 2: Demais 4 tanques estimados pelo EKF;
      - Linha 3: Vazoes virtuais (q1, q2) + comandos % das 4 bombas fisicas;
      - Linha 4: Integradores de offset do EKF (termo I);
      - Linha 5: Razoes efetivas medidas alpha1 e alpha2 (FT) comparadas aos valores nominais.
    """
    import matplotlib
    if salvar_apenas:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    arq = arq if arq else cfg.ARQUIVO_LOG
    dados = np.genfromtxt(arq, delimiter=";", names=True, dtype=None, encoding="utf-8")
    t = dados["t"].astype(float)
    nomes_cols = dados.dtype.names
    ihmpc_ativo = np.array([m in ("ihmpc", "auto") for m in dados["modo"]])
    t_ihmpc = t[ihmpc_ativo][0] if ihmpc_ativo.any() else None

    # Detecta automaticamente os 2 tanques controlados pelo cabecalho do CSV (sp_hX)
    tks_ctrl = [int(c[4:]) for c in nomes_cols if c.startswith("sp_h") and c[4:].isdigit()]
    if len(tks_ctrl) != 2:
        tks_ctrl = [i + 1 for i in indices_controlados()]

    fig, ax = plt.subplots(5, 2, figsize=(13, 14.8), sharex=True)

    # Linha 1: tanques controlados
    for c, i in enumerate(tks_ctrl):
        a = ax[0, c]
        h_m = dados["h%d" % i].astype(float)
        y_lo, y_hi = -5.0, cfg.D + 3.0
        min_abs = float(np.nanmin(h_m))
        max_abs = float(np.nanmax(h_m))

        a.plot(t, np.clip(h_m, y_lo + 0.5, y_hi - 0.5), ".", ms=2.2, color="0.60", alpha=0.55,
               label="leitura 1 Hz (min=%.0f / max=+%.0f)" % (min_abs, max_abs))
        a.plot(t, dados["hhat%d" % i], "b-", lw=2.0, label="estimado (EKF)")
        a.step(t, dados["sp_h%d" % i], "k--", where="post", lw=1.3, label="set-point")
        a.axhline(cfg.H_AVISO_ALTO, color="r", lw=0.9, ls=":", label="aviso alto (so print)")
        a.set_ylim(y_lo, y_hi)
        a.set_title("TK%d ($h_%d$ controlado) | extremos lidos: %.1f a +%.1f cm" % (i, i, min_abs, max_abs))
        a.set_ylabel("Nivel [cm]")
        a.legend(fontsize=7.5, loc="lower right", ncol=2)

    # Linha 2: niveis estimados dos demais 4 tanques (separados por coluna esquerda/direita)
    esq_rest = [k for k in (1, 3, 5) if k not in tks_ctrl]
    dir_rest = [k for k in (2, 4, 6) if k not in tks_ctrl]
    for c, grupo in enumerate((esq_rest, dir_rest)):
        a = ax[1, c]
        for k in grupo:
            a.plot(t, dados["hhat%d" % k], label="hhat%d (%s)" % (k, POSICAO_TANQUE[k]))
        a.axhline(cfg.H_AVISO_ALTO, color="r", lw=0.8, ls=":")
        a.set_ylim(0.0, cfg.D + 2.0)
        nomes_g = ", ".join("TK%d" % k for k in grupo) if grupo else "nenhum"
        a.set_title("Estimados (nao controlados): %s" % nomes_g)
        a.set_ylabel("Nivel [cm]")
        if grupo:
            a.legend(fontsize=8)

    # Linha 3: vazoes virtuais + percentual de comando das bombas boas e fracas
    pares_bombas = [("P1", "PA"), ("P2", "PB")]
    for c in range(2):
        a = ax[2, c]
        a.step(t, dados["q%d_cmd" % (c + 1)], where="post", color="C0", lw=1.6,
               label="vazao virtual $q_%d$" % (c + 1))
        a.step(t, dados["q%d_s" % (c + 1)], "k--", where="post", lw=1.0, label="alvo $u_s$")
        a.plot(t, dados["q%d_med" % (c + 1)], ".", ms=1.8, color="0.55", alpha=0.6, label="FT medido")
        a.set_ylabel("$q_%d$ [cm³/s]" % (c + 1))
        a.set_title("Canal virtual %d e esforco das bombas (%s / %s)"
                    % (c + 1, pares_bombas[c][0], pares_bombas[c][1]))

        b1, b2 = pares_bombas[c]
        if ("cmd_%s" % b1) in nomes_cols and ("cmd_%s" % b2) in nomes_cols:
            ax_pct = a.twinx()
            ax_pct.step(t, dados["cmd_%s" % b1], where="post", color="#e7298a", lw=1.1, ls="-.",
                        label="cmd %s [%%]" % b1)
            ax_pct.step(t, dados["cmd_%s" % b2], where="post", color="#7570b3", lw=1.1, ls=":",
                        label="cmd %s [%%]" % b2)
            ax_pct.set_ylim(-5.0, 108.0)
            ax_pct.set_ylabel("Comando bomba [%]")
            l1, lb1 = a.get_legend_handles_labels()
            l2, lb2 = ax_pct.get_legend_handles_labels()
            a.legend(l1 + l2, lb1 + lb2, fontsize=7.5, loc="upper left", ncol=2)
        else:
            a.legend(fontsize=8)

    # Linha 4: integradores de offset (termo I)
    nomes_est = [n[4:] for n in nomes_cols if n.startswith("est_")]
    for c in range(2):
        a = ax[3, c]
        if c < len(nomes_est):
            nome = nomes_est[c]
            a.plot(t, dados["est_%s" % nome], lw=1.6, color="C2", label="integrador %s [cm³/s]" % nome)
            a.axhline(0.0, color="0.5", ls="--", lw=0.8)
            a.set_title("Integrador de offset (termo I): %s (K_VALV fixo)" % nome)
            a.set_ylabel("cm³/s")
            a.legend(fontsize=8)
        else:
            a.text(0.5, 0.5, "Integrador desativado (EKF_PARAMETROS = [])",
                   ha="center", va="center", transform=a.transAxes)

    # Linha 5: razoes de divisao efetivas medidas (alpha1 e alpha2)
    alphas_cfg = [
        (1, "alpha1_med", cfg.ALPHA1, "P1 / (P1 + PA)"),
        (2, "alpha2_med", cfg.ALPHA2, "P2 / (P2 + PB)"),
    ]
    for c, (idx, col, a_nom, expr) in enumerate(alphas_cfg):
        a = ax[4, c]
        if col in nomes_cols:
            vals = dados[col].astype(float)
            a.plot(t, vals, lw=1.2, alpha=0.8, color="#1b9e77", label=r"$\alpha_%d$ medido (FT)" % idx)
            a.axhline(a_nom, color="k", ls="--", lw=1.1,
                      label=r"$\alpha_%d$ nominal (%.2f)" % (idx, a_nom))
            fin = vals[np.isfinite(vals)]
            media = float(np.mean(fin)) if len(fin) else float("nan")
            std = float(np.std(fin, ddof=1)) if len(fin) > 1 else 0.0
            a.set_title(r"Razao $\alpha_%d$ (%s) | media = %.3f $\pm$ %.3f" % (idx, expr, media, std))
            a.set_ylim(0.0, 1.0)
            a.set_ylabel(r"$\alpha_%d$ [-]" % idx)
            a.legend(fontsize=8, loc="upper right")
        else:
            a.text(0.5, 0.5, "Coluna %s ausente no CSV" % col,
                   ha="center", va="center", transform=a.transAxes)
        a.set_xlabel("Tempo t [s]")

    for a in ax.ravel():
        a.grid(alpha=0.3)
        if t_ihmpc is not None and t_ihmpc > 0.0:
            a.axvline(t_ihmpc, color="g", lw=1.0, ls="--")

    plt.tight_layout()
    png = arq.replace(".csv", ".png")
    plt.savefig(png, dpi=130)
    print("Grafico salvo em: %s" % png)
    if not salvar_apenas:
        plt.show()


# =============================================================================================
# INTERFACE DE LINHA DE COMANDO (CLI)
# =============================================================================================
def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return

    acao = sys.argv[1]
    try:
        if acao == "listar_opc":
            cmd_listar_opc(sys.argv[2:])
        elif acao == "teste_opc":
            b = sys.argv[2] if len(sys.argv) >= 4 else None
            v = float(sys.argv[3]) if len(sys.argv) >= 4 else None
            cmd_teste_opc(b, v)
        elif acao == "checar_bombas":
            cmd_checar_bombas()
        elif acao == "monitor":
            cmd_monitor()
        elif acao == "mapear":
            b = sys.argv[2]
            c = float(sys.argv[3]) if len(sys.argv) >= 4 else 30.0
            d = float(sys.argv[4]) if len(sys.argv) >= 5 else 15.0
            cmd_mapear(b, c, d)
        elif acao == "cal_nivel":
            tk = sys.argv[2]
            dur = float(sys.argv[3]) if len(sys.argv) >= 4 else 60.0
            cmd_cal_nivel(tk, dur)
        elif acao == "curva_bomba":
            cmd_curva_bomba(sys.argv[2], [float(x) for x in sys.argv[3:]])
        elif acao == "plotar":
            arq = sys.argv[2] if (len(sys.argv) >= 3 and not sys.argv[2].startswith("--")) else None
            cmd_plotar(arq, salvar_apenas=("--sem-janela" in sys.argv))
        else:
            print(__doc__)
    except KeyboardInterrupt:
        print("\n*** Interrompido pelo usuario (Ctrl+C) ***")
    except Exception as exc:
        print("\n*** ERRO:", type(exc).__name__, "-", exc, "***")


if __name__ == "__main__":
    main()
