# sedi

`sedi` calculates the sedimentation velocity of a spherical aerosol or
cloud particle, using the same formulation as the transport model.
It reports air density, sedimentation velocity in m/s and the particle
Reynolds number. See [Sedimentation](../model-physics.md#sedimentation)
for the equations and range of validity.

```bash
./sedi <p> <T> <r_p> <rho_p>
```

| Argument | Meaning | Unit |
| --- | --- | --- |
| `p` | Air pressure | hPa |
| `T` | Air temperature | K |
| `r_p` | Particle radius | µm |
| `rho_p` | Particle density | kg/m³ |
