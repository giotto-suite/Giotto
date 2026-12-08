"""Tile features from timm models, for Giotto's calculateImageEmbedding().

Any model timm can build works: Hugging Face hub models
("hf-hub:<org>/<name>", e.g. UNI2-h, H-optimus-0, Virchow2, Phikon) and
timm's own architectures. Gated hub models need a Hugging Face token with
access.

load(model, kwargs) builds a model once per (model, kwargs) and keeps it:
pretrained weights from the hub (optionally pinned to a `revision`) or from
a local `checkpoint` file (fine-tuned weights). weights_info(key) describes
the weights used (hub commit, checkpoint sha256, parameter count).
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
import hashlib
import os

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


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _hub_commit(repo, revision=None):
    """commit of a hub model's files in the local cache (no network)."""
    try:
        from huggingface_hub import try_to_load_from_cache
    except ImportError:
        return None
    for fn in ("model.safetensors", "pytorch_model.bin",
               "open_clip_pytorch_model.bin", "config.json"):
        p = try_to_load_from_cache(repo, fn, revision=revision)
        if isinstance(p, str):
            # .../models--org--name/snapshots/<commit>/<file>
            return os.path.basename(os.path.dirname(p))
    return None


def load(model, kwargs=None, device=None, threads=1, checkpoint=None,
         strict=True, revision=None):
    """Build `model` once and return its key.

    checkpoint: path to a local weights file (.safetensors, .pth, .bin;
    a state dict, optionally under 'state_dict' or 'model') loaded into
    the architecture instead of the pretrained weights.
    revision: hub revision (commit, branch or tag) of an hf-hub model.
    threads: torch CPU threads. 1 by default: inside an R session whose
    data.table already runs OpenMP threads, torch's own OpenMP pool crashes
    the process (segfault) when it starts more than one thread."""
    global _DEV
    kwargs = dict(kwargs or {})
    hub = model.startswith("hf-hub:")
    if revision and hub and "@" not in model:
        model = model + "@" + revision
    elif revision and not hub and "pretrained_cfg_overlay" not in kwargs:
        # a timm name whose weights live on the hub: pin them there
        cfg = timm.models.get_pretrained_cfg(model)
        hub_id = getattr(cfg, "hf_hub_id", None) if cfg else None
        if not hub_id:
            raise ValueError("`revision` needs a model whose weights are "
                             "on the Hugging Face hub")
        kwargs["pretrained_cfg_overlay"] = {
            "hf_hub_id": hub_id.split("@")[0] + "@" + revision}
    key = (model + repr(sorted(kwargs.items(), key=lambda kv: kv[0])) +
           repr((checkpoint, bool(strict))))
    if key not in _MODELS:
        if threads is not None:
            torch.set_num_threads(int(threads))
        dev = _device(device)
        pretrained = kwargs.pop("pretrained", True)
        info = {"model": model, "revision": revision,
                "checkpoint": checkpoint, "checkpoint_sha256": None,
                "hub_commit": None}
        if checkpoint:
            m = timm.create_model(model, pretrained=False, **kwargs)
            timm.models.load_checkpoint(m, checkpoint, strict=bool(strict))
            info["checkpoint_sha256"] = _sha256(checkpoint)
        else:
            m = timm.create_model(model, pretrained=pretrained, **kwargs)
            # timm fetches its own pretrained weights from the hub too
            hub_id = (model[len("hf-hub:"):] if hub else
                      (getattr(m, "pretrained_cfg", None) or {}).get(
                          "hf_hub_id"))
            hub_id = hub_id.split("@")[0] if hub_id else None
            if pretrained and hub_id:
                repo, _, rev = hub_id.partition("@")
                info["hub_commit"] = _hub_commit(repo, rev or revision)
        m = m.eval().to(dev)
        info["n_params"] = int(sum(p.numel() for p in m.parameters()))
        info["timm"] = timm.__version__
        cfg = timm.data.resolve_data_config({}, model=m)
        _MODELS[key] = (m, dev, cfg, info)
    return key


def weights_info(key):
    """the weights a loaded model uses."""
    return dict(_MODELS[key][3])


def model_config(key):
    """input size, mean and std the model was trained with."""
    _, _, cfg, _ = _MODELS[key]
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
    m, dev, cfg, _ = _MODELS[key]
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


_H5 = {}


def h5_open(path, n, ids=None):
    """create `path` for n embeddings; rows are written by embed_to_h5()."""
    import h5py
    if path in _H5:
        _H5[path].close()
    f = h5py.File(path, "w")
    f.attrs["n"] = int(n)
    if ids is not None:
        f.create_dataset("cell_ids", data=[str(i) for i in ids],
                         dtype=h5py.string_dtype())
    _H5[path] = f
    return path


def embed_to_h5(key, path, rows, tiles, masks=None, **kw):
    """embed tiles and write them to rows (0-based) of `path`'s
    'embedding' dataset (n, dim) float32, created on the first batch."""
    f = _H5[path]
    emb = embed(key, tiles, masks, **kw)
    if "embedding" not in f:
        n = int(f.attrs["n"])
        f.create_dataset("embedding", shape=(n, emb.shape[1]),
                         dtype="float32",
                         chunks=(min(n, 1024), emb.shape[1]))
    rows = np.atleast_1d(np.asarray(rows, dtype=np.int64))
    o = np.argsort(rows)
    f["embedding"][rows[o]] = emb[o]
    return int(emb.shape[1])


def h5_close(path):
    f = _H5.pop(path, None)
    if f is None:
        return None
    dim = int(f["embedding"].shape[1]) if "embedding" in f else 0
    f.close()
    return dim
