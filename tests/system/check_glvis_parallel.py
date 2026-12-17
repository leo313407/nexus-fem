#!/usr/bin/env python3

import argparse
import json
from pathlib import Path
import socket
import subprocess
import sys
import threading


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--numproc-flag", required=True)
    parser.add_argument("--nexus", required=True)
    parser.add_argument("--case", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--port", type=int, required=True)
    return parser.parse_args()


def read_stream(connection, payloads, index):
    chunks = []
    with connection:
        while True:
            chunk = connection.recv(65536)
            if not chunk:
                break
            chunks.append(chunk)
    payloads[index] = b"".join(chunks).decode("utf-8", errors="replace")


def main():
    args = parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    command = [args.mpiexec, args.numproc_flag, "2", args.nexus, args.case,
               "--device", "cpu", "--output", str(output)]

    listener = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    listener.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    listener.bind(("127.0.0.1", args.port))
    listener.listen(4)
    listener.settimeout(30.0)

    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               text=True)
    payloads = [None, None]
    readers = []
    try:
        for index in range(2):
            connection, _ = listener.accept()
            reader = threading.Thread(target=read_stream,
                                      args=(connection, payloads, index))
            reader.start()
            readers.append(reader)
        stdout, stderr = process.communicate(timeout=30)
        for reader in readers:
            reader.join(timeout=5)
        if any(reader.is_alive() for reader in readers):
            raise RuntimeError("GLVis client did not close every rank stream")
        listener.settimeout(0.25)
        try:
            extra, _ = listener.accept()
        except socket.timeout:
            extra = None
        if extra is not None:
            extra.close()
            raise RuntimeError("GLVis client opened more than two rank streams")
    except Exception:
        process.kill()
        stdout, stderr = process.communicate()
        raise
    finally:
        listener.close()
        (output / "client.stdout.log").write_text(stdout, encoding="utf-8")
        (output / "client.stderr.log").write_text(stderr, encoding="utf-8")

    if process.returncode != 0:
        raise RuntimeError(
            f"MPI GLVis client failed with {process.returncode}\n{stdout}\n{stderr}")
    if any(payload is None for payload in payloads):
        raise RuntimeError("Did not capture both GLVis rank streams")

    expected_title = "window_title 'NEXUS solution'"
    ranks = set()
    for payload in payloads:
        first_line = payload.splitlines()[0] if payload.splitlines() else ""
        fields = first_line.split()
        if len(fields) != 3 or fields[:2] != ["parallel", "2"]:
            raise RuntimeError(f"Invalid GLVis parallel header: {first_line!r}")
        ranks.add(fields[2])
        if "\nsolution\n" not in payload:
            raise RuntimeError("GLVis stream is missing the solution command")
        if expected_title not in payload:
            raise RuntimeError("GLVis rank streams do not share the logical window title")
    if ranks != {"0", "1"}:
        raise RuntimeError(f"Expected rank headers 0 and 1, got {sorted(ranks)}")

    metrics = json.loads((output / "metrics.json").read_text(encoding="utf-8"))
    if metrics["visualization_protocol"] != "parallel_collective":
        raise RuntimeError("Metrics did not record the collective parallel protocol")
    if metrics["visualization_logical_windows"] != 1:
        raise RuntimeError("One field must produce exactly one logical GLVis window")
    if metrics["visualization_rank_streams"] != 2:
        raise RuntimeError("Two ranks must produce exactly two partition streams")

    capture = {
        "connections": 2,
        "parallel_ranks": sorted(ranks),
        "logical_window_title": expected_title,
        "visualization_protocol": metrics["visualization_protocol"],
        "visualization_logical_windows": metrics["visualization_logical_windows"],
        "visualization_rank_streams": metrics["visualization_rank_streams"],
    }
    (output / "capture.json").write_text(json.dumps(capture, indent=2) + "\n",
                                         encoding="utf-8")
    print("GLVis parallel protocol accepted: one logical window, two rank streams")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"GLVis parallel protocol check failed: {error}", file=sys.stderr)
        raise
