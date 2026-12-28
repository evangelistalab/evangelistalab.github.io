// Vectors [x, y, z]

export const minus = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const times = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
export const plus = (...v) => v.reduce((a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]]);
export const inner = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const norm = a => Math.hypot(a[0], a[1], a[2]);
export const unit = a => times(a, 1 / norm(a));

// A unit vector at right angles to a unit vector
export const normalTo = a => unit(cross(a, Math.abs(a[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0]));

export const AXES = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

// Of an atom { x, y, z }
export const position = a => [a.x, a.y, a.z];
export const between = (a, b) => [a.x - b.x, a.y - b.y, a.z - b.z];
