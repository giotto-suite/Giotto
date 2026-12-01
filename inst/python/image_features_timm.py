"""Tile features from timm models, for Giotto's calculateImageFeatures().

Any model timm can build works: Hugging Face hub models
("hf-hub:<org>/<name>", e.g. UNI2-h, H-optimus-0, Virchow2, Phikon) and
timm's own architectures. Gated hub models need a Hugging Face token with
access.

load(model, kwargs) builds a model once per (model, kwargs) and keeps it.
embed(key, tiles, masks, ...) takes tiles at the image's own resolution,
resizes each to the model's input size (bicubic; the mask nearest) and
pools the model's output per tile:

  mask   the output tokens (or feature-map cells) averaged over the
         polygon's mask, weighted by the mask's area in each patch. A tile
         whose mask is empty gets the mean of the centre patches.
  model  the model's own pooled embedding (class token, or global pooling
         for convolutional models).
  mean   all output tokens / cells averaged.
"""
import numpy as np
import torch
import timm
from PIL import Image

_MODELS = {}
_DEV = None


def _mps_broken():
    """torch 2.15's MPS backend calls an API that macOS 14 lacks: the
    process aborts (NSInvalidArgumentException) on larger batches."""
    import platform
    import warnings
    mac = platform.mac_ver()[0]
    tv = tuple(int(p) for p in torch.__version__.split("+")[0].split(".")[:2])
    if mac and int(mac.split(".")[0]) < 15 and tv >= (2, 15):
        warnings.warn("torch %s cannot use the GPU (MPS) on macOS %s; using "
                      "the CPU. torch < 2.15 can." % (torch.__version__, mac))
        return True
    return False


def _device(device=None):
    if device is not None:
        if device == "mps" and _mps_broken():
            return "cpu"
        return device
    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available() and not _mps_broken():
        return "mps"
    return "cpu"


def load(model, kwargs=None, device=None, threads=1):
    """Build `model` once and return its key.

    threads: torch CPU threads. 1 by default: inside an R session whose
    data.table already runs OpenMP threads, torch's own OpenMP pool crashes
    the process (segfault) when it starts more than one thread."""
    global _DEV
    kwargs = dict(kwargs or {})
    key = model + repr(sorted(kwargs.items(), key=lambda kv: kv[0]))
    if key not in _MODELS:
        if threads is not None:
            torch.set_num_threads(int(threads))
        dev = _device(device)
        pretrained = kwargs.pop("pretrained", True)
        m = timm.create_model(model, pretrained=pretrained,
                              **kwargs).eval().to(dev)
        cfg = timm.data.resolve_data_config({}, model=m)
        _MODELS[key] = (m, dev, cfg)
    return key


def model_config(key):
    """input size, mean and std the model was trained with."""
    _, _, cfg = _MODELS[key]
    return {"input_px": int(cfg["input_size"][-1]),
            "mean": [float(v) for v in cfg["mean"]],
            "std": [float(v) for v in cfg["std"]]}


def _tokens(m, f):
    """model output -> (n, cells, dim) spatial tokens and grid side."""
    if f.ndim == 4:  # convolutional feature map (n, dim, h, w)
        n, d, h, w = f.shape
        return f.reshape(n, d, h * w).transpose(0, 2, 1), h, w
    pt = f[:, getattr(m, "num_prefix_tokens", 0):]
    g = int(round(np.sqrt(pt.shape[1])))
    if g * g != pt.shape[1]:
        raise ValueError("mask pooling needs a square grid of output tokens")
    return pt, g, g


def _cell_weights(mask, input_px, gh, gw):
    """mask (input_px, input_px) bool -> area of the mask in each cell."""
    rows = (np.arange(input_px) * gh) // input_px
    cols = (np.arange(input_px) * gw) // input_px
    cell = (rows[:, None] * gw + cols[None, :]).ravel()
    return np.bincount(cell[mask.ravel()], minlength=gh * gw).astype(np.float32)


def _centre_weights(gh, gw):
    w = np.zeros((gh, gw), np.float32)
    r = [gh // 2 - 1, gh // 2] if gh % 2 == 0 else [gh // 2]
    c = [gw // 2 - 1, gw // 2] if gw % 2 == 0 else [gw // 2]
    w[np.ix_(r, c)] = 1
    return w.ravel()


def embed(key, tiles, masks=None, input_px=None, mean=None, std=None,
          pooling="mask", batch_size=32):
    """tiles (n, h, w, 3) uint8, masks (n, h, w) bool -> (n, dim) float32."""
    m, dev, cfg = _MODELS[key]
    input_px = int(input_px or cfg["input_size"][-1])
    mu = torch.tensor(mean or cfg["mean"], dtype=torch.float32).view(1, 3, 1, 1)
    sd = torch.tensor(std or cfg["std"], dtype=torch.float32).view(1, 3, 1, 1)
    tiles = np.asarray(tiles, dtype=np.uint8)
    if pooling == "mask":
        if masks is None:
            raise ValueError("pooling = 'mask' needs masks")
        masks = np.asarray(masks, dtype=bool)
    n = tiles.shape[0]
    out = None
    for b in range(0, n, batch_size):
        idx = range(b, min(b + batch_size, n))
        x = np.stack([np.asarray(Image.fromarray(tiles[i]).resize(
            (input_px, input_px), Image.BICUBIC)) for i in idx])
        x = torch.as_tensor(x, dtype=torch.float32).permute(0, 3, 1, 2) / 255.0
        x = ((x - mu) / sd).to(dev)
        with torch.inference_mode():
            f = m.forward_features(x)
            if pooling == "model":
                emb = m.forward_head(f, pre_logits=True).float().cpu().numpy()
        if pooling != "model":
            f = f.float().cpu().numpy()
            pt, gh, gw = _tokens(m, f)
            if pooling == "mean":
                emb = pt.mean(axis=1)
            else:
                emb = np.empty((len(idx), pt.shape[2]), np.float32)
                centre = _centre_weights(gh, gw)
                for k, i in enumerate(idx):
                    mk = np.asarray(Image.fromarray(
                        masks[i].astype(np.uint8)).resize(
                        (input_px, input_px), Image.NEAREST)).astype(bool)
                    w = (_cell_weights(mk, input_px, gh, gw)
                         if mk.any() else centre)
                    emb[k] = (w @ pt[k]) / w.sum()
        if out is None:
            out = np.zeros((n, emb.shape[1]), np.float32)
        out[list(idx)] = emb
    return out
