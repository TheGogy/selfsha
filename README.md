# selfsha GPU

CUDA self-sha generator

NOTE: The kernel has been optimized for short messages (under 55 bytes).

## Compiling
```bash
nvcc -O3 -arch=native -Xcompiler -pthread selfsha.cpp sha256.cu -o selfsha
```

## Running
```bash
./selfsha "The SHA256 of this message starts with " "" 7
# MATCH: 'The SHA256 of this message starts with 2ae5164'

print -n "The SHA256 of this message starts with 2ae5164" | sha256sum
# 2ae5164ebe405c864d113b9a13930e4e3380665b1bfc9f46d9292468cdc90f7a  -
```
