"""
Exploração do servidor OPC UA (SÓ LEITURA): descobre os NodeIds dos sinais da planta.

Uso:
    python opc_explorar.py                  # lista a árvore a partir de Objects (até 4 níveis), com NodeId e valor
    python opc_explorar.py --ler            # lê, a cada 1 s, os NodeIds configurados em config.py (Ctrl+C para parar)

Nada é escrito no servidor.
"""
import sys
import time

from asyncua.sync import Client
from asyncua import ua

import config as cfg


def percorrer(no, nivel=0, max_nivel=4):
    try:
        filhos = no.get_children()
    except Exception:
        return
    for f in filhos:
        try:
            nome = f.read_browse_name().Name
            classe = f.read_node_class()
            txt = f"{'  ' * nivel}{nome:35s} {f.nodeid.to_string():35s}"
            if classe == ua.NodeClass.Variable:
                try:
                    txt += f" = {f.read_value()!r}  ({f.read_data_type_as_variant_type().name})"
                except Exception:
                    txt += " = ?"
            print(txt)
            if classe == ua.NodeClass.Object and nivel < max_nivel and nome not in ("Server",):
                percorrer(f, nivel + 1, max_nivel)
        except Exception as e:
            print("  " * nivel, "erro:", e)


def main():
    cli = Client(cfg.OPC_URL, timeout=cfg.OPC_TIMEOUT)
    if cfg.OPC_USUARIO:
        cli.set_user(cfg.OPC_USUARIO)
        cli.set_password(cfg.OPC_SENHA)
    cli.connect()
    print("conectado a", cfg.OPC_URL)
    try:
        if "--ler" in sys.argv:
            nodes = {**cfg.NODES_NIVEL, **cfg.NODES_VAZAO, **cfg.NODES_BOMBA}
            objs = {k: cli.get_node(v) for k, v in nodes.items()}
            while True:
                linha = []
                for k, n in objs.items():
                    try:
                        linha.append(f"{k}={n.read_value():.3f}")
                    except Exception as e:
                        linha.append(f"{k}=ERRO")
                print(time.strftime("%H:%M:%S"), " ".join(linha))
                time.sleep(1.0)
        else:
            percorrer(cli.nodes.objects)
    except KeyboardInterrupt:
        pass
    finally:
        cli.disconnect()


if __name__ == "__main__":
    main()
