"""
Servidor OPC UA de ensaio: expõe os mesmos NodeIds de config.py e simula a planta (TagsSimulados) por trás.

Serve para testar o caminho OPC completo (rodar_controle.py com MODO = "opc") sem a planta real.

Uso:
    python servidor_opc_simulado.py [fator_tempo]       # fator_tempo = quantos segundos de planta por segundo real
Depois, em outro terminal, com MODO = "opc", OPC_URL = "opc.tcp://localhost:4840", TEMPO_REAL = True
e FATOR_TEMPO igual ao do servidor:
    python rodar_controle.py
"""
import asyncio
import sys
import time

from asyncua import Server, ua

import config as cfg
from io_planta import TagsSimulados, TANQUES, BOMBAS


def _id(nodeid):
    # "ns=2;s=LT1" -> "LT1"
    return nodeid.split("s=")[-1]


async def main(fator):
    srv = Server()
    await srv.init()
    srv.set_endpoint("opc.tcp://0.0.0.0:4840")
    srv.set_server_name("Planta 6 tanques (simulada)")
    idx = await srv.register_namespace("urn:lic:6tanques")
    if idx != 2:
        print(f"atenção: namespace registrado com índice {idx}, e config.py usa ns=2")
    obj = await srv.nodes.objects.add_object(idx, "Planta6Tanques")

    planta = TagsSimulados(seed=1)
    v_le = {}
    for tk in TANQUES:
        v_le[tk] = await obj.add_variable(ua.NodeId(_id(cfg.NODES_NIVEL[tk]), idx), _id(cfg.NODES_NIVEL[tk]), 0.0)
    for p in BOMBAS:
        v_le[p] = await obj.add_variable(ua.NodeId(_id(cfg.NODES_VAZAO[p]), idx), _id(cfg.NODES_VAZAO[p]), 0.0)
    v_cmd = {}
    for p in BOMBAS:
        v = await obj.add_variable(ua.NodeId(_id(cfg.NODES_BOMBA[p]), idx), _id(cfg.NODES_BOMBA[p]),
                                   ua.Variant(float(planta.cmd[p]), ua.VariantType.Double))
        await v.set_writable()
        v_cmd[p] = v

    dt_real = 0.2
    print(f"servidor em opc.tcp://localhost:4840 | fator de tempo = {fator} | Ctrl+C para parar")
    async with srv:
        t_sim = 0.0
        while True:
            t0 = time.monotonic()
            cmds = {p: float(await v_cmd[p].read_value()) for p in BOMBAS}
            planta.escrever(cmds)
            planta.avancar(dt_real * fator)
            t_sim += dt_real * fator
            for nome, val in planta.ler().items():
                await v_le[nome].write_value(float(val))
            await asyncio.sleep(max(0.0, dt_real - (time.monotonic() - t0)))


if __name__ == "__main__":
    fator = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    try:
        asyncio.run(main(fator))
    except KeyboardInterrupt:
        pass
