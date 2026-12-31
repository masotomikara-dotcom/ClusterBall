# ClusterBall CLI

The command line uses CLI11. The default persistent state file is `$HOME/.clusterball/state.bin`; set `CLUSTERBALL_STATE_FILE` to use another path.

## Build

```sh
pkg install clang cmake git
cd ~
/sdcard/ClusterBall/run_arm64.sh
```

CMake fetches CLI11 v2.7.2. Enable the GoogleTest targets with `-DCLUSTERBALL_BUILD_TESTS=ON`.

## Commands

Add an atom. The mass is resolved from the isotope database using atomic number and neutron number.

```sh
clusterball add 1 0 0 0 0 --velocity 0 0 0 --charge 0
clusterball add 8 8 2.5 0 0 --dipole 0 0 0
```

The `--velocity`, `--charge` and `--dipole` options belong only to `add`.

Initialize velocities and calculate the starting energy:

```sh
clusterball init --temperature 300 --seed 1234
```

The `--temperature` and `--seed` options belong only to `init`. Positive temperature requires at least two atoms. No thermostat is activated.

Run continuous velocity-Verlet integration with a default timestep of 0.001 ps. Supply a positional timestep to override it.

```sh
clusterball start
clusterball start 0.0005
```

The process runs in the foreground. From another terminal, request a pause or stop:

```sh
clusterball pause
clusterball stop
```

Both requests end the current continuous run and persist the latest checkpoint. Ctrl+C also pauses the run. The runtime checkpoints every 10,000 integration steps.

Advance a fixed number of steps:

```sh
clusterball step 0.001 1000
```

Other commands:

```sh
clusterball remove 3
clusterball retry
clusterball status
```

Mutating and stepping commands are rejected while a continuous run holds the state lock.
