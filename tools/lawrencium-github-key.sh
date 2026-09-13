#!/bin/bash
# Run on a Lawrencium login node. Prints the SSH public key to send to Clade, who adds it
# to the private repo as a read-only deploy key. Nothing secret is printed.
set -euo pipefail
mkdir -p "$HOME/.ssh" && chmod 700 "$HOME/.ssh"
KEY="$HOME/.ssh/id_ed25519"
if [ ! -f "$KEY" ]; then
  ssh-keygen -t ed25519 -N "" -C "lawrencium-$(hostname -s)" -f "$KEY"
fi
echo "----- paste the next line to Clade -----"
cat "$KEY.pub"
echo "---------------------------------------"
