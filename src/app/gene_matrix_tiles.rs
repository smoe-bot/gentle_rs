//! Shared viewport clipping for the probe/transcript and RNA junction matrices.
use eframe::egui::{self, Rect, Ui};

pub(super) fn visible(offset: f32, room: f32, step: f32, count: usize) -> std::ops::Range<usize> {
    let first = (offset / step).floor() as usize;
    let end = ((offset + room.max(0.0)) / step).ceil() as usize;
    first.min(count)..end.min(count)
}

// The first row and column stay fixed. Clip both paint and hit targets at their edges.
pub(super) fn tile(ui: &mut Ui, salt: impl egui::AsIdSalt, rect: Rect, clip: Rect) -> Ui {
    let mut child = ui.new_child(
        egui::UiBuilder::new()
            .scope_id(ui.scope_id().with(salt))
            .max_rect(rect.shrink(2.0))
            .layout(egui::Layout::centered_and_justified(
                egui::Direction::TopDown,
            )),
    );
    child.shrink_clip_rect(clip.intersect(rect));
    child
}
