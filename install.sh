#!/bin/bash
set -euo pipefail

SCRIPT_NAME="rieux_short_reads_mapping.sh"
COMMAND_NAME="rieux_short_reads_mapping"
DEST_DIR="$HOME/.local/bin"
REPO_DIR="$(cd "$(dirname "$0")" && pwd)"
SCRIPT_PATH="$REPO_DIR/$SCRIPT_NAME"

usage() {
    cat <<EOF
Usage:
  ./install.sh --mode command
  ./install.sh --mode source

Modes:
  command   Install a runnable command in ~/.local/bin
  source    Add 'source <repo>/rieux_short_reads_mapping.sh' to your shell rc file

Examples:
  ./install.sh --mode command
  ./install.sh --mode source
EOF
}

if [ $# -ne 2 ] || [ "$1" != "--mode" ]; then
    usage
    exit 1
fi

MODE="$2"

if [ ! -f "$SCRIPT_PATH" ]; then
    echo "Error: $SCRIPT_NAME not found in repository root."
    exit 1
fi

detect_shell_rc() {
    if [[ "${SHELL:-}" == *"zsh"* ]]; then
        echo "$HOME/.zshrc"
    elif [[ "${SHELL:-}" == *"bash"* ]]; then
        echo "$HOME/.bashrc"
    else
        echo ""
    fi
}

ensure_path() {
    local shell_rc="$1"

    mkdir -p "$DEST_DIR"

    if [[ ":$PATH:" != *":$DEST_DIR:"* ]]; then
        if [ -n "$shell_rc" ]; then
            if ! grep -Fq "export PATH=\"$DEST_DIR:\$PATH\"" "$shell_rc" 2>/dev/null; then
                {
                    echo ""
                    echo "# Added by rieux_short_reads_mapping installer"
                    echo "export PATH=\"$DEST_DIR:\$PATH\""
                } >> "$shell_rc"
            fi
            echo "Added $DEST_DIR to PATH in $shell_rc"
            echo "Reload your shell with: source $shell_rc"
        else
            echo "Could not detect bash or zsh automatically."
            echo "Please add this line manually to your shell configuration:"
            echo "export PATH=\"$DEST_DIR:\$PATH\""
        fi
    else
        echo "$DEST_DIR is already in your PATH."
    fi
}

install_command_mode() {
    local shell_rc
    shell_rc="$(detect_shell_rc)"

    mkdir -p "$DEST_DIR"

    cat > "$DEST_DIR/$COMMAND_NAME" <<EOF
#!/bin/bash
source "$SCRIPT_PATH"
rieux_short_reads_mapping "\$@"
EOF

    chmod +x "$DEST_DIR/$COMMAND_NAME"

    echo "Installed command:"
    echo "  $DEST_DIR/$COMMAND_NAME"

    ensure_path "$shell_rc"

    echo ""
    echo "After reloading your shell, you can run:"
    echo "  $COMMAND_NAME -i <fastq_dir> -r <target.fasta> -g <target.gff3> [options]"
}

install_source_mode() {
    local shell_rc
    shell_rc="$(detect_shell_rc)"

    if [ -z "$shell_rc" ]; then
        echo "Could not detect bash or zsh automatically."
        echo "Please add this line manually to your shell configuration:"
        echo "source \"$SCRIPT_PATH\""
        exit 0
    fi

    if ! grep -Fq "source \"$SCRIPT_PATH\"" "$shell_rc" 2>/dev/null; then
        {
            echo ""
            echo "# Added by rieux_short_reads_mapping installer"
            echo "source \"$SCRIPT_PATH\""
        } >> "$shell_rc"
        echo "Added source line to $shell_rc"
    else
        echo "Source line already present in $shell_rc"
    fi

    echo ""
    echo "Reload your shell with:"
    echo "  source $shell_rc"
    echo ""
    echo "Then run:"
    echo "  rieux_short_reads_mapping -i <fastq_dir> -r <target.fasta> -g <target.gff3> [options]"
}

case "$MODE" in
    command)
        install_command_mode
        ;;
    source)
        install_source_mode
        ;;
    *)
        usage
        exit 1
        ;;
esac
