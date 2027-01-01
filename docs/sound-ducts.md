# From a measured profile to the sound ducts of the sea

- Measurements: two profiles of the Argo float 6901032, in the Ligurian Sea
  on 30 November 2012 and farther west on 22 January 2013, from 5 to 984 m
  (Argo GDAC, CC BY 4.0, [data notice](examples/data/NOTICE.md)).
- The tests compute every value of this page again for each version, and
  fail if one changes.

Sound bends towards the depth where it is slowest, and is trapped there. A
minimum of its speed is thus a **duct**; at the surface, which reflects the
sound, the minimum may be the surface itself. The family `ocean-acoustics`
holds the formulas of the rays and of the losses, and `ocean-profiles` those
of the cutoffs. This page applies them to measurements, level by level.

## The speed of sound

A float gives the pressure, the temperature and the Practical Salinity. The
salinity is first converted to the scale nomogram takes:

```python
c = value(
    "chen_millero1977_speed_of_sound",
    "m/s",
    S=Q_(PSS78.to_reference(s), "kg/kg"),
    t=Q_(t, "degC"),
    p=Q_(p, "dbar"),
)
```

Where the depth is known rather than the pressure,
`coppens1981_speed_of_sound` and `medwin1975_speed_of_sound` take it. Keep
one formula for a whole profile: what matters here is a difference of speeds,
often of less than 1 m/s.

## List every minimum

The script keeps a minimum when the speed rises by at least 0.2 m/s on both
sides of it. No rise is asked above the shallowest one, since the surface
reflects the sound. In November it finds four:

| Depth | Speed of sound | Duct |
|---|---|---|
| surface (5.6 m, the first level) | 1514.48 m/s | down to 36 m, where the speed is 1514.98 m/s |
| 84 m | 1507.18 m/s | the deep channel, whose axis this is |
| 123 m | 1507.43 m/s | a second minimum inside the channel |
| 151 m | 1507.73 m/s | a third one |

Two limits of this list:

- a search that stops at the lowest minimum misses the surface duct, and the
  layers of the channel;
- the threshold is a choice: with 0.1 m/s, two more minima appear.

## The surface duct

| Quantity | Formula | Value |
|---|---|---|
| Gradient | `sound_speed_gradient_between_levels` | 0.0166 s⁻¹ |
| Cutoff frequency | `urick1979_surface_duct_longest_wavelength` | 836 Hz |
| Limiting ray, source at 10 m | `sound_duct_limiting_ray_angle` | 1.37° |
| Skip distance | `surface_duct_skip_distance` | 5.1 km |
| Transition range, source at 10 m | `sound_duct_transition_range` | 750 m |

The gradient is that of the pressure alone: the layer is mixed. Below 836 Hz,
the sound no longer fits in the duct and leaks out of it. The cutoff is no
sharp limit, and the formula stands for a smooth surface.

## The convergence zone

A ray that leaves the base of the layer horizontally dives through the
channel and is horizontal again at the critical depth, 558 m, where the sound
is as fast as at the base. The float went down to 984 m: the sea is at least
426 m deeper than the critical depth, and the ray comes back up.

The distance it covers is the sum of its layers, twice:

```python
layers = value(
    "sound_ray_distance_in_layer",
    "m",
    theta_1=Q_(np.arcsin(speed[:-1] / c[start]), "rad"),
    c_1=Q_(speed[:-1], "m/s"),
    c_2=Q_(speed[1:], "m/s"),
    g=Q_(np.diff(speed) / np.diff(depth), "1/s"),
)
return critical, 2 * float(layers.sum())
```

| Method | Range |
|---|---|
| sum of the layers | 23.6 km |
| `coppens1979_convergence_zone_range`, from a height and two speeds | 20.4 km |

The second replaces the profile with two straight lines: here it is 14 %
shorter, with the lowest speed measured taken for that of their elbow. At the range of the first, for a gain of 10 dB and a pH of 8.1, a
value assumed, the loss is 79 dB at 1 kHz and 101 dB at 10 kHz: the
absorption (`ainslie_mccolm1998_sound_absorption`), 0.07 and 0.99 dB/km,
makes the difference.

## When there is no duct

- **In January**, the sea is mixed: the speed grows from 1504.3 m/s at the
  surface to 1521.3 m/s at 980 m. The only minimum is the surface, and the
  whole water column bends the sound towards it. There is no deep axis, and
  no base to measure.
- **On a sunny afternoon**, the first metres warm up. Add 0.3 °C to the first
  level of November, and nothing at 10 m: the minimum leaves the surface for
  10.5 m, and a source near the surface is no longer in the duct. This is a
  calculation, not a measurement.

## What these formulas do not do

They follow rays in a sea that changes with the depth alone. They give neither
the field of pressure, nor the shadow zones, nor the effect of a slope or of a
front: a propagation model does. The atmosphere has the same ducts for radio
waves, with the same law between the thickness and the longest wavelength:
see `purves1974_longest_trapped_wavelength` and the
[evaporation duct](evaporation-duct.md).
