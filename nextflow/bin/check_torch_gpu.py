#!/usr/bin/env python3
"""Fail unless this environment's PyTorch can compute on the GPU of this node.

Runs one small matrix product on the GPU. torch.cuda.is_available() is not enough: it can be True on a card
that the torch build has no kernels for, and the tool then fails, or (SignalP on gpu05, P100) ends with
exit 0 and no output. Run it with the tool's own python3. The message names the torch that was loaded, because
a torch in ~/.local replaces the one in the tool's environment. Exit 0 when usable, 1 with the reason when not.
"""
import sys


def main():
    name, version = "no GPU", "torch not loaded"
    try:
        import torch
        version = "torch %s from %s" % (getattr(torch, "__version__", "?"), getattr(torch, "__file__", "?"))
        if not torch.cuda.is_available():
            raise RuntimeError("torch finds no CUDA device")
        name = torch.cuda.get_device_name(0)
        x = torch.ones(8, 8, device="cuda")
        if (x @ x).sum().item() != 512:
            raise RuntimeError("wrong result of a test calculation")
    except Exception as e:  # any failure here means the tool cannot use this GPU
        print("ERROR: GPU not usable (%s, %s): %s" % (name, version, e), file=sys.stderr)
        return 1
    print("GPU OK: %s, %s" % (name, version), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
