#!/bin/sh
set -eu

project=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd -P)
local_setup="$project/.clonodefs"
uv_version=0.13.10
uv="$local_setup/bin/uv-$uv_version"

case "$(uname -s)/$(uname -m)" in
    Darwin/arm64)
        platform=aarch64-apple-darwin
        sha256=e419bf07533bdbf48795fc793601c834dd79db57a8c49ce8e25cfe3a8639958d ;;
    Darwin/x86_64)
        platform=x86_64-apple-darwin
        sha256=153e03197588204c04fc4c81cc4bafbfa4280222a385e4ee36a87aeec0ae63b4 ;;
    Linux/aarch64|Linux/arm64)
        platform=aarch64-unknown-linux-musl
        sha256=68174084fe40b6300361c5b2038066120dc62c92920c22a0f31f6fc74b066b57 ;;
    Linux/x86_64)
        platform=x86_64-unknown-linux-musl
        sha256=5597970380083a340b7983af05a84824b4db1c62b7059c796935b7fd6dc95fd2 ;;
    *)
        echo 'The ClonoDefs launcher supports macOS and Linux on Intel/AMD and ARM64.' >&2
        exit 2 ;;
esac

if [ ! -x "$uv" ]; then
    echo 'Setting up ClonoDefs in this folder. The first run downloads its tools.' >&2
    mkdir -p "$local_setup/bin"
    staging=$(mktemp -d "$local_setup/uv.XXXXXXXX")
    trap 'rm -rf -- "$staging"' EXIT
    trap 'exit 1' HUP INT TERM
    archive="$staging/uv.tar.gz"
    url="https://github.com/astral-sh/uv/releases/download/$uv_version/uv-$platform.tar.gz"
    if command -v curl >/dev/null 2>&1; then
        curl --fail --silent --show-error --location --retry 2 \
            --connect-timeout 15 --max-time 240 --output "$archive" "$url"
    elif command -v wget >/dev/null 2>&1; then
        if ! wget -q --timeout=60 --tries=3 --hsts-file="$local_setup/wget-hsts" \
            -O "$archive" "$url"; then
            echo 'The setup download failed. Check your internet connection and try again.' >&2
            exit 2
        fi
    else
        echo 'First-time setup needs curl or wget to download the environment tools.' >&2
        exit 2
    fi
    if command -v sha256sum >/dev/null 2>&1; then
        digest=$(sha256sum < "$archive")
    else
        digest=$(shasum -a 256 < "$archive")
    fi
    if [ "${digest%% *}" != "$sha256" ]; then
        echo 'The environment tool download failed its checksum. Try the command again.' >&2
        exit 2
    fi
    tar -xzf "$archive" -C "$staging" "uv-$platform/uv"
    mv -f -- "$staging/uv-$platform/uv" "$uv"
    rm -rf -- "$staging"
    trap - EXIT HUP INT TERM
fi

export UV_CACHE_DIR="$local_setup/cache"
export UV_PYTHON_INSTALL_DIR="$local_setup/python"
export UV_PYTHON_BIN_DIR="$local_setup/bin"
export UV_PROJECT_ENVIRONMENT="$local_setup/venv"
export UV_PYTHON_INSTALL_BIN=0
exec "$uv" --no-config run --project "$project" --locked --managed-python \
    --python 3.14 --no-env-file --no-active clonodefs --install-tools "$@"
