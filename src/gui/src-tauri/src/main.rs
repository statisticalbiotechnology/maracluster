// No console window next to the GUI on Windows in release builds.
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::sync::Mutex;
use tauri::{AppHandle, Emitter, Manager, State};
use tauri_plugin_shell::{process::CommandChild, process::CommandEvent, ShellExt};

// The running maracluster process, if any.
struct Running(Mutex<Option<CommandChild>>);

#[tauri::command]
fn read_text(path: String) -> Result<String, String> {
    std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))
}

#[tauri::command]
fn write_text(path: String, text: String) -> Result<(), String> {
    std::fs::write(&path, text).map_err(|e| format!("{path}: {e}"))
}

#[tauri::command]
fn mkdir(path: String) -> Result<(), String> {
    std::fs::create_dir_all(&path).map_err(|e| format!("{path}: {e}"))
}

// Starts "maracluster <args>" from the binary bundled as a resource (Linux:
// /usr/lib/maracluster-gui, so it does not clash with the maracluster
// package in /usr/bin). Its output comes as "output" events, one line each,
// and its end as an "exit" event with the exit code (null if it was killed).
#[tauri::command]
fn run(app: AppHandle, running: State<Running>, args: Vec<String>) -> Result<(), String> {
    let mut slot = running.0.lock().unwrap();
    if slot.is_some() {
        return Err("MaRaCluster is already running".into());
    }
    let exe = app
        .path()
        .resource_dir()
        .map_err(|e| e.to_string())?
        .join(format!("maracluster{}", std::env::consts::EXE_SUFFIX));
    let (mut rx, child) = app
        .shell()
        .command(exe)
        .args(args)
        .spawn()
        .map_err(|e| e.to_string())?;
    *slot = Some(child);
    tauri::async_runtime::spawn(async move {
        while let Some(event) = rx.recv().await {
            match event {
                CommandEvent::Stdout(line) | CommandEvent::Stderr(line) => {
                    let _ = app.emit("output", String::from_utf8_lossy(&line).trim_end().to_string());
                }
                CommandEvent::Error(e) => {
                    let _ = app.emit("output", e);
                }
                CommandEvent::Terminated(status) => {
                    *app.state::<Running>().0.lock().unwrap() = None;
                    let _ = app.emit("exit", status.code);
                }
                _ => {}
            }
        }
    });
    Ok(())
}

#[tauri::command]
fn stop(running: State<Running>) -> Result<(), String> {
    match running.0.lock().unwrap().take() {
        Some(child) => child.kill().map_err(|e| e.to_string()),
        None => Ok(()),
    }
}

fn main() {
    tauri::Builder::default()
        .plugin(tauri_plugin_dialog::init())
        .plugin(tauri_plugin_shell::init())
        .manage(Running(Mutex::new(None)))
        .invoke_handler(tauri::generate_handler![read_text, write_text, mkdir, run, stop])
        .run(tauri::generate_context!())
        .expect("error while running MaRaCluster GUI");
}
