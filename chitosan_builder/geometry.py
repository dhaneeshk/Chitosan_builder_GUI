from __future__ import annotations

import math

Vec3 = tuple[float, float, float]


def add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def dot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a: Vec3, b: Vec3) -> Vec3:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a: Vec3) -> float:
    return math.sqrt(dot(a, a))


def normalize(a: Vec3) -> Vec3:
    length = norm(a)
    if length == 0:
        raise ValueError("Cannot normalize a zero-length vector")
    return scale(a, 1.0 / length)


def centroid(points: list[Vec3]) -> Vec3:
    if not points:
        return (0.0, 0.0, 0.0)
    n = float(len(points))
    return (
        sum(p[0] for p in points) / n,
        sum(p[1] for p in points) / n,
        sum(p[2] for p in points) / n,
    )


def rotate_point_around_axis(point: Vec3, axis_a: Vec3, axis_b: Vec3, angle_deg: float) -> Vec3:
    """Rotate a point around an arbitrary axis using Rodrigues' formula."""
    theta = math.radians(angle_deg)
    u = normalize(sub(axis_b, axis_a))
    v = sub(point, axis_a)
    cos_t = math.cos(theta)
    sin_t = math.sin(theta)
    term1 = scale(v, cos_t)
    term2 = scale(cross(u, v), sin_t)
    term3 = scale(u, dot(u, v) * (1.0 - cos_t))
    return add(axis_a, add(add(term1, term2), term3))


def rotate_xyz(point: Vec3, rx: float, ry: float, rz: float) -> Vec3:
    x, y, z = point
    ax = math.radians(rx)
    ay = math.radians(ry)
    az = math.radians(rz)

    cy, sy = math.cos(ay), math.sin(ay)
    cx, sx = math.cos(ax), math.sin(ax)
    cz, sz = math.cos(az), math.sin(az)

    y, z = y * cx - z * sx, y * sx + z * cx
    x, z = x * cy + z * sy, -x * sy + z * cy
    x, y = x * cz - y * sz, x * sz + y * cz
    return (x, y, z)
