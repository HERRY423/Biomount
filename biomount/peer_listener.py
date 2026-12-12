"""Linux helper executed with python -IS *inside* unshare -Urn. Standard library only."""

import array
import fcntl
import os
import socket
import struct
import sys


def main(fd, command):
    with socket.socket(fileno=int(fd)) as control, socket.socket() as listener:
        # Bring up loopback only. The listening socket stays in this network namespace
        # when passed to the parent. No host socket or control channel reaches BioMCP.
        flags = fcntl.ioctl(listener, 0x8913, struct.pack("16sH22x", b"lo", 0))  # SIOCGIFFLAGS
        value = struct.unpack_from("H", flags, 16)[0]
        fcntl.ioctl(listener, 0x8914, struct.pack("16sH22x", b"lo", value | 1))  # SIOCSIFFLAGS
        listener.bind(("127.0.0.1", 0))
        listener.listen(16)
        base = "http://127.0.0.1:" + str(listener.getsockname()[1])
        control.sendmsg([b"L"], [(socket.SOL_SOCKET, socket.SCM_RIGHTS, array.array("i", [listener.fileno()]))])
    # BioMCP also asks Open Targets for optional context. Give it an immediate
    # local policy denial instead of letting DNS retries exhaust the FUSE deadline.
    os.environ.update(BIOMCP_MYGENE_BASE=base, BIOMCP_UNIPROT_BASE=base, BIOMCP_OPENTARGETS_BASE=base + "/disabled")
    os.execvp(command[0], command)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
