#!/bin/bash
# Lawrencium: make plain `ssh git@github.com` offer the repo's deploy key.
# The cluster's ~/.ssh/config offers another identity (a perceus key) and probably sets
# IdentitiesOnly, so a plain clone never offers ~/.ssh/id_ed25519. The first matching value
# in ssh_config wins, so the github block is PREPENDED, and the old config is backed up and
# kept below it.
set -u
CFG="$HOME/.ssh/config"
mkdir -p "$HOME/.ssh" && chmod 700 "$HOME/.ssh"

echo "== existing config =="
[ -f "$CFG" ] && cat "$CFG" || echo "(none)"
if [ -f "$CFG" ]; then
  cp -a "$CFG" "$CFG.bak-$(date +%Y%m%d%H%M%S)"
fi

if ! grep -qE '^[[:space:]]*Host[[:space:]]+github\.com' "$CFG" 2>/dev/null; then
  tmp="$(mktemp)"
  cat > "$tmp" <<'BLOCK'
Host github.com
  HostName github.com
  User git
  IdentityFile ~/.ssh/id_ed25519
  IdentitiesOnly yes

BLOCK
  [ -f "$CFG" ] && cat "$CFG" >> "$tmp"
  mv "$tmp" "$CFG"
  echo "== added a github.com block at the top =="
fi
chmod 600 "$CFG"

echo "== config now =="
cat "$CFG"
echo "== test =="
ssh -T git@github.com 2>&1 | tail -2
echo "== done =="
