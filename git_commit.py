#!/usr/bin/env python3
"""
Automatically commit and push all changes in the Protein Modeling folder to GitHub.

Usage:
    python3 git_commit.py                    # Auto-generated commit message
    python3 git_commit.py "Custom message"   # Custom commit message
    python3 git_commit.py --daemon           # Run as background daemon (every 5 min)
"""

import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

# GitHub Personal Access Token
GITHUB_PAT = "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"
REPO_URL = "github.com/goderguy/protein-modeling.git"

# Daemon settings
SYNC_INTERVAL_SECONDS = 300  # 5 minutes


def run_cmd(cmd: list[str], cwd: Path) -> tuple[int, str, str]:
    """Run a command and return exit code, stdout, stderr."""
    result = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    return result.returncode, result.stdout.strip(), result.stderr.strip()


def git_sync(commit_message: str = None, silent: bool = False) -> bool:
    """
    Stage all changes, commit, and push to GitHub.
    
    Args:
        commit_message: Optional custom commit message. If None, auto-generates one.
        silent: If True, suppress output (for daemon mode).
    
    Returns:
        True if successful (or no changes), False on error.
    """
    repo_dir = Path(__file__).parent
    
    def log(msg):
        if not silent:
            print(msg)
    
    # Generate commit message if not provided
    if not commit_message:
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        commit_message = f"Auto-sync: {timestamp}"
    
    log(f"[git_sync] Repository: {repo_dir}")
    
    # Step 1: Check status
    code, stdout, stderr = run_cmd(["git", "status", "--porcelain"], repo_dir)
    if code != 0:
        log(f"[git_sync] Error checking status: {stderr}")
        return False
    
    if not stdout:
        log("[git_sync] No changes to commit.")
        return True
    
    log(f"[git_sync] Changes detected ({len(stdout.splitlines())} files)")
    log(f"[git_sync] Commit message: {commit_message}")
    
    # Step 2: Stage all changes
    code, stdout, stderr = run_cmd(["git", "add", "-A"], repo_dir)
    if code != 0:
        log(f"[git_sync] Error staging changes: {stderr}")
        return False
    log("[git_sync] Staged all changes.")
    
    # Step 3: Commit
    code, stdout, stderr = run_cmd(["git", "commit", "-m", commit_message], repo_dir)
    if code != 0:
        if "nothing to commit" in stderr or "nothing to commit" in stdout:
            log("[git_sync] Nothing to commit.")
            return True
        log(f"[git_sync] Error committing: {stderr}")
        return False
    log("[git_sync] Committed successfully.")
    
    # Step 4: Set remote URL with token
    auth_url = f"https://{GITHUB_PAT}@{REPO_URL}"
    run_cmd(["git", "remote", "set-url", "origin", auth_url], repo_dir)
    
    # Step 5: Push
    log("[git_sync] Pushing to GitHub...")
    code, stdout, stderr = run_cmd(["git", "push", "origin", "main"], repo_dir)
    
    # Step 6: Clean up token from URL (security)
    clean_url = f"https://{REPO_URL}"
    run_cmd(["git", "remote", "set-url", "origin", clean_url], repo_dir)
    
    if code != 0:
        log(f"[git_sync] Error pushing: {stderr}")
        return False
    
    log("[git_sync] ✓ Successfully synced to GitHub!")
    return True


def run_daemon():
    """Run as a background daemon, syncing every SYNC_INTERVAL_SECONDS."""
    print(f"[git_sync] Starting daemon mode (sync every {SYNC_INTERVAL_SECONDS}s)")
    print(f"[git_sync] Press Ctrl+C to stop")
    
    while True:
        try:
            timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
            print(f"\n[{timestamp}] Checking for changes...")
            git_sync(silent=False)
            time.sleep(SYNC_INTERVAL_SECONDS)
        except KeyboardInterrupt:
            print("\n[git_sync] Daemon stopped.")
            break


def main():
    """Main entry point."""
    args = sys.argv[1:]
    
    # Check for daemon mode
    if "--daemon" in args or "-d" in args:
        run_daemon()
        return
    
    # Get optional commit message from command line
    commit_message = None
    if args:
        commit_message = " ".join(args)
    
    success = git_sync(commit_message)
    sys.exit(0 if success else 1)


if __name__ == "__main__":
    main()
