"""Frozen RC2 forward classes extracted verbatim from the pinned training source.
Source SHA256: f895d4a71266cbc9d852a256163a0b10aae2674123dc4d7da37ea2bfaef48d5f
The legacy M12Model docstring mentions 256; the actual constant is 604.
"""
import math
import torch
from torch import nn
from torch.nn import functional as F
EMB_DIM=1280
PROJ_DIM=256
N_HEADS=8
N_SELF_LAYERS=2
N_CROSS_LAYERS=3
DROPOUT=0.15
WINDOW=50
KIN_MAX_LEN=604


class SinusoidalPosEnc(nn.Module):
    def __init__(self, d_model: int, max_len: int = 512):
        super().__init__()
        pe = torch.zeros(max_len, d_model)
        pos = torch.arange(0, max_len).unsqueeze(1).float()
        div = torch.exp(torch.arange(0, d_model, 2).float() * (-math.log(10000.0) / d_model))
        pe[:, 0::2] = torch.sin(pos * div)
        pe[:, 1::2] = torch.cos(pos * div)
        self.register_buffer("pe", pe.unsqueeze(0))

    def forward(self, x, offset: int = 0):
        L = x.size(1)
        return x + self.pe[:, offset: offset + L, :]


class CrossAttnLayer(nn.Module):
    def __init__(self, d: int = PROJ_DIM, heads: int = N_HEADS, drop: float = DROPOUT):
        super().__init__()
        self.norm_q  = nn.LayerNorm(d)
        self.norm_kv = nn.LayerNorm(d)
        self.cross   = nn.MultiheadAttention(d, heads, dropout=drop, batch_first=True)
        self.norm_ff = nn.LayerNorm(d)
        self.ff      = nn.Sequential(
            nn.Linear(d, d * 4), nn.GELU(), nn.Dropout(drop),
            nn.Linear(d * 4, d), nn.Dropout(drop),
        )

    def forward(self, query: torch.Tensor, key_value: torch.Tensor,
                kv_mask: torch.Tensor = None) -> torch.Tensor:
        q_res = query
        q     = self.norm_q(query)
        kv    = self.norm_kv(key_value)
        if kv_mask is not None:
            safe_mask = kv_mask.clone()
            all_masked = safe_mask.all(dim=1)
            if all_masked.any():
                safe_mask[all_masked, 0] = False
        else:
            safe_mask = None
        # need_weights=True (canonical): the need_weights=False memory
        # optimisation was tested for numerical equivalence and FAILED
        # (max abs logit diff 0.0536 vs tolerance 1e-4, job 7965,
        # 2026-09-11) -- rejected per instruction, using canonical
        # need_weights=True even though it costs more memory.
        attended, _ = self.cross(q, kv, kv, key_padding_mask=safe_mask, need_weights=True)
        query = q_res + attended
        query = query + self.ff(self.norm_ff(query))
        return query


class SelfAttnLayer(nn.Module):
    def __init__(self, d: int = PROJ_DIM, heads: int = N_HEADS, drop: float = DROPOUT):
        super().__init__()
        self.norm1 = nn.LayerNorm(d)
        self.attn  = nn.MultiheadAttention(d, heads, dropout=drop, batch_first=True)
        self.norm2 = nn.LayerNorm(d)
        self.ff    = nn.Sequential(
            nn.Linear(d, d * 4), nn.GELU(), nn.Dropout(drop),
            nn.Linear(d * 4, d), nn.Dropout(drop),
        )

    def forward(self, x: torch.Tensor, x_mask: torch.Tensor = None) -> torch.Tensor:
        x_res = x
        x     = self.norm1(x)
        key_padding_mask = None
        if x_mask is not None:
            key_padding_mask = (x_mask == 0)
            safe = key_padding_mask.clone()
            all_masked = safe.all(dim=1)
            if all_masked.any():
                safe[all_masked, 0] = False
            key_padding_mask = safe
        # need_weights=True (canonical): see CrossAttnLayer for why need_weights=False was rejected.
        att, _ = self.attn(x, x, x, key_padding_mask=key_padding_mask, need_weights=True)
        x = x_res + att
        x = x + self.ff(self.norm2(x))
        return x


class M12Model(nn.Module):
    """Matched control: same architecture as the full-kinase ablation but KIN_MAX_LEN=256."""
    def __init__(self):
        super().__init__()
        self.kin_proj = nn.Sequential(nn.Linear(EMB_DIM, PROJ_DIM), nn.LayerNorm(PROJ_DIM))
        self.sub_proj = nn.Sequential(nn.Linear(EMB_DIM, PROJ_DIM), nn.LayerNorm(PROJ_DIM))
        self.kin_pos = SinusoidalPosEnc(PROJ_DIM, max_len=KIN_MAX_LEN + 2)
        self.sub_pos = SinusoidalPosEnc(PROJ_DIM, max_len=2 * WINDOW + 2)
        self.kin_self = nn.ModuleList([
            SelfAttnLayer(PROJ_DIM, N_HEADS, DROPOUT) for _ in range(N_SELF_LAYERS)
        ])
        self.cross_layers = nn.ModuleList([
            CrossAttnLayer(PROJ_DIM, N_HEADS, DROPOUT) for _ in range(N_CROSS_LAYERS)
        ])
        self.kin_contrastive = nn.Sequential(
            nn.Linear(PROJ_DIM, PROJ_DIM), nn.ReLU(), nn.Linear(PROJ_DIM, PROJ_DIM),
        )
        self.classifier = nn.Sequential(
            nn.Linear(PROJ_DIM * 2, 512), nn.GELU(), nn.Dropout(DROPOUT),
            nn.Linear(512, 256),          nn.GELU(), nn.Dropout(DROPOUT),
            nn.Linear(256, 1),
        )

    def forward(self, kin_seq: torch.Tensor, kin_mask: torch.Tensor,
                sub_seq: torch.Tensor) -> tuple:
        K = self.kin_proj(kin_seq)
        K = self.kin_pos(K)
        for layer in self.kin_self:
            K = layer(K, kin_mask)   # mask self-attn over padded kinase tail too

        kin_valid = kin_mask.unsqueeze(-1)
        kin_sum   = (K * kin_valid).sum(dim=1)
        kin_count = kin_valid.sum(dim=1).clamp(min=1)
        kin_global = kin_sum / kin_count
        kin_proj   = F.normalize(self.kin_contrastive(kin_global), dim=-1)

        S = self.sub_proj(sub_seq)
        S = self.sub_pos(S)

        kv_mask = (kin_mask == 0)
        for layer in self.cross_layers:
            S = layer(S, K, kv_mask=kv_mask)

        site_tok = S[:, WINDOW, :]
        fused  = torch.cat([site_tok, kin_global], dim=1)
        logits = self.classifier(fused).squeeze(-1)
        return logits, kin_proj
