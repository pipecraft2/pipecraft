#!/usr/bin/env bash
# CI only (engine-matrix.yml): prepare container engines on a GitHub ubuntu-24.04
# runner. Usage: engine-setup.sh <docker|podman>-<rootful|rootless>
#                engine-setup.sh both
# `both` leaves rootful Docker running and also starts the rootful Podman socket.
set -euxo pipefail
mode="$1"

stop_docker() {
  sudo systemctl stop docker.socket docker.service containerd.service
  sudo rm -f /var/run/docker.sock
}

if [[ "$mode" == *-rootless ]]; then
  # A user systemd instance like a desktop login has, and the userns that
  # Ubuntu 24.04's AppArmor blocks by default for unconfined binaries.
  sudo loginctl enable-linger "$USER"
  export XDG_RUNTIME_DIR="/run/user/$(id -u)"
  echo "XDG_RUNTIME_DIR=$XDG_RUNTIME_DIR" >> "$GITHUB_ENV"
  until [ -S "$XDG_RUNTIME_DIR/bus" ]; do sleep 1; done
  sudo sysctl -w kernel.apparmor_restrict_unprivileged_userns=0
fi

case "$mode" in
  docker-rootful) ;;
  docker-rootless)
    stop_docker
    command -v newuidmap >/dev/null || sudo apt-get install -y -qq uidmap
    # The runner has no Docker apt repo; the official script installs the static rootless build.
    curl -fsSL https://get.docker.com/rootless | sh
    # DOCKER_HOST stays unset: PipeCraft has to find $XDG_RUNTIME_DIR/docker.sock itself.
    ;;
  podman-rootful)
    stop_docker
    sudo systemctl start podman.socket
    sudo chmod 755 /run/podman
    sudo chmod 666 /run/podman/podman.sock
    ;;
  podman-rootless)
    stop_docker
    systemctl --user start podman.socket
    ;;
  both)
    sudo systemctl start podman.socket
    sudo chmod 755 /run/podman
    sudo chmod 666 /run/podman/podman.sock
    ;;
  *) echo "unknown mode: $mode" >&2; exit 2 ;;
esac
