"""FastAPI service for tomoflow_api (session 6). Run: uvicorn server:app --port 8000 ; docs at /docs.  No interface yet (Next.js not started)."""
from fastapi import FastAPI, HTTPException
from pydantic import BaseModel, Field
import numpy as np
import tomoflow_api as T

app = FastAPI(title="tomoflow", version="0.1", description="Tomographic electron flow (arXiv 2503.14461), p = 0, B = 0, diffuse walls. Research software: read the `validity` block of every answer.")


def _clean(v):
    if isinstance(v, np.ndarray):
        return [None if (isinstance(x, float) and x != x) else x for x in v.tolist()]      # NaN (masked wall points) -> null: JSON has no NaN
    return v


def tolist(d):
    return {k: _clean(v) for k, v in d.items()}


class Channel(BaseModel):
    ke: float = Field(gt=0, le=1); ko: float = Field(gt=0, le=20); G: float = Field(gt=0, le=50); n: int = Field(201, ge=5, le=2001)
    inv_rc: float = Field(0.0, ge=0, le=20); p: int = Field(0)


class Ring(BaseModel):
    a: float = Field(gt=0.05, le=50); ke: float = Field(gt=0, le=1); ko: float = Field(2.0, gt=0, le=20); G: float = Field(2.0, gt=0, le=50)
    inv_rc: float = Field(0.0, ge=0, le=20); p: int = Field(0)


class Constriction(BaseModel):
    a: float = Field(0.15, gt=0, lt=0.5); ke: float = Field(0.05, gt=0, le=1); ko: float = Field(2.0, gt=0, le=20); G: float = Field(2.0, gt=0, le=50)
    L: float = Field(2.0, gt=0, le=20); nx: int = Field(32, ge=8, le=64); ny: int = Field(32, ge=8, le=64)
    inv_rc: float = Field(0.0, ge=0, le=20); p: int = Field(0); shape: str = Field("cos")


@app.get("/health")
def health():
    return {"ok": True}


@app.post("/channel")
def channel(p: Channel):
    if p.p not in (0, 4):
        raise HTTPException(422, 'p must be 0 or 4')
    return tolist(T.channel_solve(p.ke, p.ko, p.G, p.n, p.inv_rc, p.p))


@app.post("/ring")
def ring(p: Ring):
    if p.p not in (0, 4):
        raise HTTPException(422, 'p must be 0 or 4')
    return tolist(T.ring_solve(p.a, p.ke, p.ko, p.G, p.inv_rc, p.p))


@app.post("/constriction")
def constriction(p: Constriction):
    if p.p not in (0, 4) or p.shape not in ('cos', 'sq', 'warp'):
        raise HTTPException(422, 'p must be 0 or 4; shape cos, sq or warp')
    try:
        return tolist(T.constriction_solve(**p.model_dump()))
    except np.linalg.LinAlgError as e:
        raise HTTPException(422, f"solver failed: {e}")
