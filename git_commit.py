#!/usr/bin/env python3
"""
Automatically commit and push all changes in the Protein Modeling folder to GitHub.

Usage:
    python3 git_commit.py                    # Auto-generated commit message
    python3 git_commit.py "Custom message"   # Custom commit message
"""

import subprocess
import sys
from datetime import datetime
from pathlib import Path

# GitHub Personal Access Token (same as macro-data repo)
GITHUB_PAT = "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"
REPO_URL = "github.com/goderguy/protein-modeling.git"


def run_cmd(cmd: list[str], cwd: Path) -> tuple[int, str, str]:
    """Run a command and return exit code, stdout, stderr."""
    result = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    return result.returncode, result.stdout.strip(), result.stderr.strip()


def git_commit_and_push(commit_message: str = None) -> bool:
    """
    Stage all changes, commit, and push to GitHub.
    
    Args:
        commit_message: Optional custom commit message. If None, auto-generates one.
    
    Returns:
        True if successful, False otherwise.
    """
    repo_dir = Path(__file__).parent
    
    # Generate commit message if not provided
    if not commit_message:
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        commit_message = f"Auto-commit: {timestamp}"
    
    print(f"[git_commit] Repository: {repo_dir}")
    print(f"[git_commit] Commit message: {commit_message}")
    
    # Step 1: Check status
    code, stdout, stderr = run_cmd(["git", "status", "--porcelain"], repo_dir)
    if code != 0:
        print(f"[git_commit] Error checking status: {stderr}")
        return False
    
    if not stdout:
        print("[git_commit] No changes to commit.")
        return True
    
    print(f"[git_commit] Changes detected:\n{stdout[:500]}{'...' if len(stdout) > 500 else ''}")
    
    # Step 2: Stage all changes
    code, stdout, stderr = run_cmd(["git", "add", "-A"], repo_dir)
    if code != 0:
        print(f"[git_commit] Error staging changes: {stderr}")
        return False
    print("[git_commit] Staged all changes.")
    
    # Step 3: Commit
    code, stdout, stderr = run_cmd(["git", "commit", "-m", commit_message], repo_dir)
    if code != 0:
        print(f"[git_commit] Error committing: {stderr}")
        return False
    print(f"[git_commit] Committed successfully.")
    
    # Step 4: Set remote URL with token
    auth_url = f"https://{GITHUB_PAT}@{REPO_URL}"
    code, _, stderr = run_cmd(["git", "remote", "set-url", "origin", auth_url], repo_dir)
    if code != 0:
        # If remote doesn't exist, add it
        code, _, stderr = run_cmd(["git", "remote", "add", "origin", auth_url], repo_dir)
        if code != 0:
            print(f"[git_commit] Error setting remote: {stderr}")
            return False
    
    # Step 5: Push
    print("[git_commit] Pushing to GitHub...")
    code, stdout, stderr = run_cmd(["git", "push", "-u", "origin", "main"], repo_dir)
    
    # Step 6: Remove token from remote URL (security)
    clean_url = f"https://{REPO_URL}"
    run_cmd(["git", "remote", "set-url", "origin", clean_url], repo_dir)
    
    if code != 0:
        print(f"[git_commit] Error pushing: {stderr}")
        return False
    
    print("[git_commit] Successfully pushed to GitHub!")
    return True


def main():
    """Main entry point."""
    # Get optional commit message from command line
    commit_message = None
    if len(sys.argv) > 1:
        commit_message = " ".join(sys.argv[1:])
    
    success = git_commit_and_push(commit_message)
    sys.exit(0 if success else 1)


if __name__ == "__main__":
    main()

