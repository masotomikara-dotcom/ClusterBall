# ClusterBall CLI Build Guide for audit
This guide covers building the ClusterBall computational backend and audit CLI on Linux, Android, and Windows.

## 1. Requirements

- C++17 compatible compiler
- CMake 3.16 or newer
- Git
- Internet for CMake FetchContent dependencies

### Dependencies

| Dependency | Version | Purpose |
|---|---|---|
| CLI11 | v2.7.2 | Command-line interface |
| GoogleTest | v1.17.0 | Unit and regression tests |

## 2. Linux x86-64

### Install dependencies

For Ubuntu or Debian:

```bash
sudo apt update
sudo apt install build-essential cmake git
````

### Clone the repository

```bash
git clone https://github.com/masotomikara-dotcom/ClusterBall
cd ClusterBall
git checkout refactor/domain-cli11
```

### Configure and build

```bash
cmake -S . -B build \
    -DCLUSTERBALL_BUILD_CLI=ON \
    -DCLUSTERBALL_BUILD_TESTS=ON

cmake --build build -j"$(nproc)"
```

### Run tests and CLI

```bash
ctest --test-dir build --output-on-failure
./build/clusterball --help
```

### 3\. Linux ARM64

A native ARM64 build does not require cross-compilation.

### Install dependencies

```bash
sudo apt update
sudo apt install build-essential cmake git
```

### Clone and build

```bash
git clone https://github.com/masotomikara-dotcom/ClusterBall
cd ClusterBall
git checkout refactor/domain-cli11
cmake -S . -B build \
    -DCLUSTERBALL_BUILD_CLI=ON \
    -DCLUSTERBALL_BUILD_TESTS=ON

cmake --build build -j"$(nproc)"
ctest --test-dir build --output-on-failure
```

### 4\. Android ARM64 (Termux)

### Install dependencies

```bash
pkg update
pkg install clang cmake make git
```

### Clone and build

```bash
git clone https://github.com/masotomikara-dotcom/ClusterBall
cd ClusterBall
git checkout refactor/domain-cli11

cmake -S . -B build \
    -DCMAKE_CXX_COMPILER=clang++ \
    -DCLUSTERBALL_BUILD_CLI=ON \
    -DCLUSTERBALL_BUILD_TESTS=ON

cmake --build build -j"$(nproc)"
ctest --test-dir build --output-on-failure
```

### 5\. Windows x86-64

Native Windows builds are not currently supported by the CLI because it uses POSIX APIs, including `flock`, `fcntl.h`, and `unistd.h`.

Use WSL2 with Ubuntu instead.

### Install WSL2

Open PowerShell as Administrator:

```powershell
wsl --install -d Ubuntu
```

Restart if required, then open Ubuntu from the Start menu.

### Build inside WSL2

Follow the Linux x86-64 instructions in Section 2.

Do not build the Linux executable inside WSL2 and expect it to run as a native Windows executable.

### 6\. Build Options

| CMake option            | Default | Description                     |
| ----------------------- | ------- | ------------------------------- |
| CLUSTERBALL_BUILD_CLI   | OFF     | Build the audit CLI             |
| CLUSTERBALL_BUILD_TESTS | OFF     | Build unit and regression tests |

To build only the computational backend:

```bash
cmake -S . -B build
cmake --build build -j"$(nproc)"
```

### 7\. Clean Build

Remove the existing build directory and configure from scratch:

```bash
rm -rf build

cmake -S . -B build \
    -DCLUSTERBALL_BUILD_CLI=ON \
    -DCLUSTERBALL_BUILD_TESTS=ON

cmake --build build -j"$(nproc)"
ctest --test-dir build --output-on-failure
```
A clean build is recommended when changing the compiler, target architecture, or toolchain.

### 8\. Platform Notes

* Build natively for the target architecture whenever possible.

* x86-64 and ARM64 builds produce different executables. Do not copy executables between architectures.

* ARM64-specific assembly kernels are not configured as separate CMake targets in the current build configuration.

* The current CMake configuration builds the computational backend, audit CLI, and tests. It does not define a Vulkan renderer target.

* Keep separate state files when testing different architectures. State-file portability has not been established.

* Windows users should use WSL2. Native Windows compilation is not covered by this guide.

* ARM64 instructions apply only to ARM64 systems. Do not request ARM64 build instructions for x86-64 devices.

### 9\. Troubleshooting

### CMake cannot download dependencies

Check internet connectivity and access to GitHub. Dependencies are fetched through CMake FetchContent.

### Compiler not found

```bash
g++ --version
clang++ --version
```

### Build fails after changing architecture or compiler

Remove the existing build directory and configure again:

```bash
rm -rf build

cmake -S . -B build \
    -DCLUSTERBALL_BUILD_CLI=ON \
    -DCLUSTERBALL_BUILD_TESTS=ON

cmake --build build -j"$(nproc)"
```

### Tests fail

```bash
ctest --test-dir build --output-on-failure
```

Inspect the first failing test before changing compiler flags or optimization settings.