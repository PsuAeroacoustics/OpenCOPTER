# Tilter and lifter

Two propellers: a five-bladed tilting rotor ("tilter", 110 rad/s, tilted 45 deg) and a four-bladed lift rotor
("lifter", 100 rad/s), at 30 m/s. The noise is computed at 49 observers on a 30.48 m sphere, read from
`spherical_observers.inp`.

| file | contents |
|---|---|
| `tilter_lifter.json5` | the aircraft: connection frames, tilt hinges and rotor placement |
| `tilterAero.json5`, `lifterAero.json5` | rotor and blade geometry, included by `tilter_lifter.json5` |
| `tilter_lifter_params.json5` | computational parameters and the flight condition |
| `tilter_lifter_observers.json5` | observer settings |

Run from any directory:

    python3 oc_fly/oc_fly --aero -input_geom oc_fly/example/tilter_lifter/tilter_lifter.json5

Then run `wopwop3` in that directory, as for the other examples. The polars come from `oc_fly/example/polars`,
and the acoustics settings from `oc_fly/example/acoustics_total_noise.json`.
