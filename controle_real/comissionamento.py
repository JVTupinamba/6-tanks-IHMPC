"""
Comissionamento da planta de 6 tanques via OPC DA (OpenOPC / iFIX) - Python 3.8.

Subcomandos (rode nesta ordem no laboratorio):
  1. python comissionamento.py teste_opc [BOMBA CMD]
        Mede latencia de leitura, checa qualidade de todas as tags e, se passar BOMBA CMD
        (ex: P1 20), escreve o comando, espera 3 s e le de volta para confirmar se o iFIX aceitou.

  2. python comissionamento.py mapear BOMBA [CMD] [DURACAO_S]
        Aciona UMA bomba (ex: P1 30 15) e mostra qual FT e qual PT subiram primeiro/mais,
        para conferir se a numeracao das tags no config.py bate com a planta fisica.

  3. python comissionamento.py cal_nivel TK
        Calibracao de 2 pontos com a regua (ex: TK3). Imprime CAL_NIVEL["TK3"] para o config.py.

  4. python comissionamento.py cal_vazao BOMBA
        Converte unidade do FT (L/min, L/h) ou calibra por balde/proveta + cronometro.
        Imprime CAL_VAZAO["P1"] para o config.py.

  5. python comissionamento.py curva_bomba BOMBA c1 c2 c3 ...
        Levanta a curva % -> cm3/s ja removendo zona morta (zeros repetidos) e garantindo
        monotonicidade para np.interp. Imprime CAL_BOMBA["P1"] para o config.py.

Ctrl+C em qualquer modo zera as 4 bombas imediatamente.
"""
import sys
import time
import numpy as np

import config as cfg
from io_planta import Conversor, abrir_planta, TANQUES, BOMBAS


def conectar_opc_direto():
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
    pares = [(cfg.TAGS_BOMBA[p], float(cfg.COMANDO_MIN)) for p in BOMBAS]
    opc.write(pares)


# =============================================================================================
# 1. TESTE DE OPC (LATENCIA, QUALIDADE E ESCRITA/READBACK NO iFIX)
# =============================================================================================
def cmd_teste_opc(bomba=None, valor=None):
    opc = conectar_opc_direto()
    todas_tags = {**cfg.TAGS_NIVEL, **cfg.TAGS_VAZAO, **cfg.TAGS_BOMBA}
    nomes = list(todas_tags.keys())
    enderecos = [todas_tags[k] for k in nomes]

    try:
        print("=== 1. Teste de leitura e latencia (10 ciclos) ===")
        tempos_ms = []
        ultima_leitura = None
        for i in range(10):
            t0 = time.perf_counter()
            ultima_leitura = opc.read(enderecos)
            tempos_ms.append((time.perf_counter() - t0) * 1e3)
            time.sleep(0.2)

        print("Latencia de leitura: media = %.1f ms | max = %.1f ms"
              % (np.mean(tempos_ms), np.max(tempos_ms)))
        if np.max(tempos_ms) > 1500:
            print("ATENCAO: OPC lento -> considere aumentar TS para 8.0 ou 10.0 s no config.py")

        print("\nValores brutos atuais e qualidade:")
        ruins = []
        for nome, (tag, val, qual, ts) in zip(nomes, ultima_leitura):
            ok = (val is not None) and ("Good" in str(qual))
            status = "OK" if ok else "ERRO"
            print("  %-4s (%-32s) = %-12r | qual=%-10s [%s]" % (nome, tag, val, qual, status))
            if not ok:
                ruins.append(nome)
        if ruins:
            print("\nAVISO: tags com leitura ruim:", ruins)

        if bomba is not None and valor is not None:
            if bomba not in BOMBAS:
                raise ValueError("Bomba invalida. Use uma de: %s" % BOMBAS)
            tag_b = cfg.TAGS_BOMBA[bomba]
            print("\n=== 2. Teste de escrita + readback em %s (%s) ===" % (bomba, tag_b))
            print("Escrevendo %.2f ..." % valor)
            t0 = time.perf_counter()
            res = opc.write((tag_b, float(valor)))
            dt_esc = (time.perf_counter() - t0) * 1e3
            print("Retorno da escrita: %r (%.1f ms)" % (res, dt_esc))

            print("Aguardando 3.0 s para checar se o iFIX mantem o valor...")
            time.sleep(3.0)
            val_lido, qual_lido, _ = opc.read(tag_b)
            print("Valor lido de volta: %r (qual=%s)" % (val_lido, qual_lido))

            if val_lido is None or abs(float(val_lido) - float(valor)) > 0.5:
                print("ALERTA: o valor NAO se manteve! Verifique se o painel esta em REMOTO,")
                print("se a malha no iFIX esta em MANUAL e se .F_CV aceita escrita externa.")
            else:
                print("SUCESSO: o iFIX aceitou e manteve o comando.")

            print("Zerando %s..." % bomba)
            opc.write((tag_b, float(cfg.COMANDO_MIN)))
    finally:
        try:
            if bomba is not None:
                zerar_bombas_opc(opc)
        except Exception as e:
            print("!!! Falha ao zerar bombas:", e, "-> DESLIGUE NO PAINEL !!!")
        opc.close()


# =============================================================================================
# 2. MAPEAMENTO FISICO (QUAL BOMBA VAI PARA QUAL FT E QUAL PT)
# =============================================================================================
def cmd_mapear(bomba, comando=30.0, duracao=15.0):
    if bomba not in BOMBAS:
        raise ValueError("Bomba invalida. Use uma de: %s" % BOMBAS)
    planta = abrir_planta()
    try:
        print("Lendo linha de base (3 s com bombas zeradas)...")
        planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        base_n, base_v = [], []
        for _ in range(3):
            b = planta.ler()
            base_n.append([b[tk] for tk in TANQUES])
            base_v.append([b[p] for p in BOMBAS])
            time.sleep(1.0)
        n0 = np.mean(base_n, axis=0)
        v0 = np.mean(base_v, axis=0)

        print("Acionando APENAS %s com comando = %.1f por %.0f s..." % (bomba, comando, duracao))
        cmd = {p: cfg.COMANDO_MIN for p in BOMBAS}
        cmd[bomba] = float(comando)
        planta.escrever(cmd)

        max_dn = np.zeros(len(TANQUES))
        max_dv = np.zeros(len(BOMBAS))
        for seg in range(1, int(duracao) + 1):
            time.sleep(1.0)
            b = planta.ler()
            dn = np.array([b[tk] for tk in TANQUES]) - n0
            dv = np.array([b[p] for p in BOMBAS]) - v0
            max_dn = np.where(np.abs(dn) > np.abs(max_dn), dn, max_dn)
            max_dv = np.where(np.abs(dv) > np.abs(max_dv), dv, max_dv)
            print("t=%2ds | dFT=%s | dPT=%s"
                  % (seg, np.round(dv, 2).tolist(), np.round(dn, 2).tolist()))

        planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})

        print("\n=== Resumo do teste para %s ===" % bomba)
        ordem_ft = sorted(zip(BOMBAS, max_dv), key=lambda x: -abs(x[1]))
        ordem_pt = sorted(zip(TANQUES, max_dn), key=lambda x: -x[1])
        print("Vazoes que mais variaram (sinal bruto):", [(k, round(float(v), 2)) for k, v in ordem_ft])
        print("Niveis que mais subiram  (sinal bruto):", [(k, round(float(v), 2)) for k, v in ordem_pt])
        print("\nConvencao esperada do modelo: P1->TK1, P2->TK2, PA->TK4, PB->TK3.")
        print("Se o FT ou PT principal nao bateu, troque as tags correspondentes no config.py.")
    finally:
        try:
            planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        except Exception as e:
            print("!!! Falha ao zerar bombas:", e, "-> DESLIGUE NO PAINEL !!!")
        planta.fechar()


# =============================================================================================
# 3. CALIBRACAO DE NIVEL (2 PONTOS NA REGUA -> CAL_NIVEL)
# =============================================================================================
def media_bruta_tag(planta, chave, n_amostras=5, dt=1.0):
    vals = []
    for _ in range(n_amostras):
        vals.append(planta.ler()[chave])
        time.sleep(dt)
    return float(np.mean(vals)), float(np.std(vals))


def cmd_cal_nivel(tk):
    if tk not in TANQUES:
        raise ValueError("Tanque invalido. Use um de: %s" % TANQUES)
    planta = abrir_planta()
    try:
        print("=== Calibracao de nivel de %s ===" % tk)
        input("1) Deixe %s no NIVEL 1 (ex: ~5 a 8 cm, acima da zona morta do sensor) e aperte Enter..." % tk)
        x1, s1 = media_bruta_tag(planta, tk)
        print("   Leitura bruta media 1: %.4f (desvio=%.4f)" % (x1, s1))
        h1 = float(input("   Digite a altura medida na regua [cm] para o nivel 1: ").replace(",", "."))

        input("2) Leve %s ao NIVEL 2 (ex: ~18 a 20 cm) e aperte Enter..." % tk)
        x2, s2 = media_bruta_tag(planta, tk)
        print("   Leitura bruta media 2: %.4f (desvio=%.4f)" % (x2, s2))
        h2 = float(input("   Digite a altura medida na regua [cm] para o nivel 2: ").replace(",", "."))

        if abs(x2 - x1) < 1e-6:
            raise RuntimeError("Leituras brutas iguais (%.4f e %.4f); verifique o sensor." % (x1, x2))
        a = (h2 - h1) / (x2 - x1)
        b = h1 - a * x1
        print("\nCole no config.py:")
        print('CAL_NIVEL["%s"] = (%.6f, %.6f)' % (tk, a, b))
    finally:
        planta.fechar()


# =============================================================================================
# 4. CALIBRACAO DE VAZAO (UNIDADE DO FT OU BALDE + CRONOMETRO -> CAL_VAZAO)
# =============================================================================================
def cmd_cal_vazao(bomba):
    if bomba not in BOMBAS:
        raise ValueError("Bomba invalida. Use uma de: %s" % BOMBAS)
    print("=== Calibracao do medidor de vazao FT de %s ===" % bomba)
    print("Escolha a unidade que o FT entrega no iFIX:")
    print("  1) cm3/s (ja calibrado)")
    print("  2) L/min")
    print("  3) L/h")
    print("  4) Calibrar na pratica (balde/proveta + cronometro em 2 pontos)")
    op = input("Opcao [1-4]: ").strip()

    if op == "1":
        print('\nCole no config.py:\nCAL_VAZAO["%s"] = (1.0, 0.0)' % bomba)
        return
    if op == "2":
        print('\nCole no config.py:\nCAL_VAZAO["%s"] = (%.6f, 0.0)' % (bomba, 1000.0 / 60.0))
        return
    if op == "3":
        print('\nCole no config.py:\nCAL_VAZAO["%s"] = (%.6f, 0.0)' % (bomba, 1000.0 / 3600.0))
        return

    planta = abrir_planta()
    try:
        pts = []
        for idx in (1, 2):
            input("\n%d) Ajuste a bomba %s no ponto %d (pelo iFIX) e aperte Enter para ler o FT..." % (idx, bomba, idx))
            x, s = media_bruta_tag(planta, bomba)
            print("   FT bruto medio: %.4f (desvio=%.4f)" % (x, s))
            vol = float(input("   Volume coletado na proveta/balde [mL = cm3] (0 se bomba parada): ").replace(",", "."))
            if vol > 0:
                dt = float(input("   Tempo de coleta [s]: ").replace(",", "."))
                q = vol / dt
            else:
                q = 0.0
            print("   Vazao real calculada: %.2f cm3/s" % q)
            pts.append((x, q))

        (x1, q1), (x2, q2) = pts
        if abs(x2 - x1) < 1e-6:
            raise RuntimeError("Leituras brutas do FT iguais; verifique o medidor.")
        a = (q2 - q1) / (x2 - x1)
        b = q1 - a * x1
        print("\nCole no config.py:")
        print('CAL_VAZAO["%s"] = (%.6f, %.6f)' % (bomba, a, b))
    finally:
        planta.fechar()


# =============================================================================================
# 5. CURVA DA BOMBA (% -> cm3/s) COM LIMPEZA AUTOMATICA DE ZONA MORTA
# =============================================================================================
def cmd_curva_bomba(bomba, comandos, t_patamar=20.0, dt=2.0, limiar_zero=1.5):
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
            alto = False
            n_passos = max(2, int(t_patamar / dt))
            for _ in range(n_passos):
                b = planta.ler()
                h = conv.niveis_cm(b)
                q = conv.vazoes_cm3s(b)[bomba]
                leituras.append(q)
                if np.any(h >= cfg.H_ALARME_ALTO):
                    alto = True
                    break
                time.sleep(dt)

            if alto:
                print("ALERTA: nivel alto com comando %.1f -> bomba zerada, ensaio encerrado." % c)
                planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
                break

            q_med = float(np.mean(leituras[len(leituras) // 2:]))
            pts_brutos.append((q_med, float(c)))
            print("%s: comando %6.1f -> vazao %7.2f cm3/s" % (bomba, c, q_med))

        # Limpeza da zona morta e garantia de vazoes estritamente crescentes para np.interp
        qs_limpos, cs_limpos = [0.0], [float(cfg.COMANDO_MIN)]
        for q_med, c in sorted(pts_brutos, key=lambda x: x[1]):
            if q_med <= limiar_zero:
                continue  # descarta comandos na zona morta (vazao ~0)
            if q_med <= qs_limpos[-1] + 0.5:
                print("AVISO: ponto (q=%.2f, cmd=%.1f) ignorado por nao ser crescente." % (q_med, c))
                continue
            qs_limpos.append(round(q_med, 2))
            cs_limpos.append(round(c, 2))

        print("\nTabela limpa (sem zona morta repetida) - cole no config.py:")
        print('CAL_BOMBA["%s"] = (%s, %s)' % (bomba, qs_limpos, cs_limpos))
    finally:
        try:
            planta.escrever({p: cfg.COMANDO_MIN for p in BOMBAS})
        except Exception as e:
            print("!!! Falha ao zerar bombas:", e, "-> DESLIGUE NO PAINEL !!!")
        planta.fechar()


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return
    acao = sys.argv[1]
    try:
        if acao == "teste_opc":
            b = sys.argv[2] if len(sys.argv) >= 4 else None
            v = float(sys.argv[3]) if len(sys.argv) >= 4 else None
            cmd_teste_opc(b, v)
        elif acao == "mapear":
            b = sys.argv[2]
            c = float(sys.argv[3]) if len(sys.argv) >= 4 else 30.0
            d = float(sys.argv[4]) if len(sys.argv) >= 5 else 15.0
            cmd_mapear(b, c, d)
        elif acao == "cal_nivel":
            cmd_cal_nivel(sys.argv[2])
        elif acao == "cal_vazao":
            cmd_cal_vazao(sys.argv[2])
        elif acao == "curva_bomba":
            cmd_curva_bomba(sys.argv[2], [float(x) for x in sys.argv[3:]])
        else:
            print(__doc__)
    except KeyboardInterrupt:
        print("\n*** Interrompido pelo usuario (Ctrl+C) ***")
    except Exception as e:
        print("\n*** ERRO:", type(e).__name__, "-", e, "***")


if __name__ == "__main__":
    main()