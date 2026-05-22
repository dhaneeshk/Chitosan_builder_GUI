from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import math

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True)
class SxmPreview:
    width: int
    height: int
    pixels: list[int]
    note: str
    scan_range_nm: tuple[float, float] | None = None


@dataclass(frozen=True)
class SxmFrame:
    key: str
    width: int
    height: int
    values: NDArray[np.float64]
    note: str
    scan_range_nm: tuple[float, float] | None = None


@dataclass(frozen=True)
class SxmData:
    frames: list[SxmFrame]
    scan_range_nm: tuple[float, float] | None = None


@dataclass(frozen=True)
class DataChannel:
    name: str
    unit: str
    direction: str
    calibration: float
    offset: float


def load_sxm_preview(path: str | Path, max_side: int = 512) -> SxmPreview:
    """Return a grayscale image from a Nanonis SXM file.

    The preferred path parses the real big-endian float image data and extracts
    the forward Z channel. A byte-level preview is retained as a fallback for
    files that do not match the expected Nanonis layout.
    """
    data = Path(path).read_bytes()
    try:
        sxm = load_sxm_data(path, max_side=max_side)
        frame = _preferred_frame(sxm.frames)
        pixels = _scale_to_grayscale(frame.values).ravel().tolist()
        return SxmPreview(frame.width, frame.height, pixels, frame.note, frame.scan_range_nm)
    except Exception as exc:
        fallback = _load_byte_preview(data, max_side=max_side)
        return SxmPreview(fallback.width, fallback.height, fallback.pixels, f"fallback byte preview ({exc})")


def load_sxm_data(path: str | Path, max_side: int = 512) -> SxmData:
    data = Path(path).read_bytes()
    header_end = data.find(b":SCANIT_END:")
    binary_marker = data.find(b"\x1a\x04", header_end)
    if header_end < 0 or binary_marker < 0:
        raise ValueError("missing SXM data marker")

    header = data[:header_end].decode("latin1", errors="replace")
    header_fields = _parse_header_fields(header)
    width, height = _parse_int_pair(header_fields["SCAN_PIXELS"])
    scan_range_m = _parse_float_pair(header_fields.get("SCAN_RANGE", "0 0"))
    channels = _parse_data_info(header)
    if not channels:
        raise ValueError("missing DATA_INFO channels")

    payload = data[binary_marker + 2 :]
    pixels_per_frame = width * height
    frame_bytes = pixels_per_frame * 4
    expected_frames = sum(2 if ch.direction.lower() == "both" else 1 for ch in channels)
    if len(payload) < expected_frames * frame_bytes:
        raise ValueError("binary payload shorter than DATA_INFO requires")
    range_nm = (scan_range_m[0] * 1e9, scan_range_m[1] * 1e9)
    raw_frames = np.frombuffer(payload[: expected_frames * frame_bytes], dtype=">f4").reshape(expected_frames, height, width)

    frames: list[SxmFrame] = []
    frame_index = 0
    for channel in channels:
        directions = ["forward", "backward"] if channel.direction.lower() == "both" else [channel.direction]
        for direction in directions:
            # Keep the vendor frame ordering exactly as stored. Do not mirror
            # backward scans or flip rows here; users can compare channels as-is.
            values = raw_frames[frame_index].astype(np.float64) * channel.calibration + channel.offset
            out_values = _downsample(values, max_side)
            out_height, out_width = out_values.shape
            key = f"{channel.name} {direction} ({channel.unit})"
            note = f"{key}, {width}x{height}, range {range_nm[0]:.2f} x {range_nm[1]:.2f} nm"
            frames.append(SxmFrame(key, out_width, out_height, out_values, note, range_nm))
            frame_index += 1
    return SxmData(frames, range_nm)


def _preferred_frame(frames: list[SxmFrame]) -> SxmFrame:
    for frame in frames:
        if frame.key.lower().startswith("z forward"):
            return frame
    return frames[0]


def _parse_header_fields(header: str) -> dict[str, str]:
    fields: dict[str, str] = {}
    current_key: str | None = None
    current_lines: list[str] = []
    for line in header.splitlines():
        if line.startswith(":") and line.endswith(":") and len(line) > 2:
            if current_key is not None:
                fields[current_key] = "\n".join(current_lines).strip()
            current_key = line.strip(":")
            current_lines = []
        elif current_key is not None:
            current_lines.append(line)
    if current_key is not None:
        fields[current_key] = "\n".join(current_lines).strip()
    return fields


def _parse_data_info(header: str) -> list[DataChannel]:
    fields = _parse_header_fields(header)
    block = fields.get("DATA_INFO", "")
    channels: list[DataChannel] = []
    for line in block.splitlines():
        parts = line.split()
        if len(parts) < 6 or not parts[0].lstrip("+-").isdigit():
            continue
        channels.append(
            DataChannel(
                name=parts[1],
                unit=parts[2],
                direction=parts[3],
                calibration=float(parts[4]),
                offset=float(parts[5]),
            )
        )
    return channels


def _parse_int_pair(text: str) -> tuple[int, int]:
    parts = text.split()
    if len(parts) < 2:
        raise ValueError(f"expected integer pair, got {text!r}")
    return int(parts[0]), int(parts[1])


def _parse_float_pair(text: str) -> tuple[float, float]:
    parts = text.split()
    if len(parts) < 2:
        return (0.0, 0.0)
    return float(parts[0]), float(parts[1])


def _downsample(values: NDArray[np.float64], max_side: int) -> NDArray[np.float64]:
    height, width = values.shape
    step = max(1, math.ceil(max(width, height) / max_side))
    if step == 1:
        return values
    return values[::step, ::step]


def _scale_to_grayscale(values: NDArray[np.float64]) -> NDArray[np.uint8]:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return np.full(values.shape, 128, dtype=np.uint8)
    lo, hi = np.percentile(finite, [1, 99])
    if hi <= lo:
        lo = float(np.min(finite))
        hi = float(np.max(finite))
    if hi <= lo:
        return np.full(values.shape, 128, dtype=np.uint8)
    clipped = np.clip(values, lo, hi)
    clipped = np.nan_to_num(clipped, nan=lo, posinf=hi, neginf=lo)
    return ((clipped - lo) * 255.0 / (hi - lo)).astype(np.uint8)


def _load_byte_preview(data: bytes, max_side: int) -> SxmPreview:
    marker = b":SCANIT_END:"
    start = data.find(marker)
    if start >= 0:
        start += len(marker)
    else:
        start = min(len(data), 4096)
    payload = data[start:]
    if not payload:
        payload = data

    side = int(len(payload) ** 0.5)
    side = max(32, min(max_side, side))
    needed = side * side
    if len(payload) < needed:
        payload = payload + bytes(needed - len(payload))
    payload = payload[:needed]

    vals = list(payload)
    lo = min(vals)
    hi = max(vals)
    if hi == lo:
        pixels = [128] * needed
    else:
        pixels = [int((v - lo) * 255 / (hi - lo)) for v in vals]
    return SxmPreview(side, side, pixels, "byte-level SXM preview; calibrated parser can be refined later")
